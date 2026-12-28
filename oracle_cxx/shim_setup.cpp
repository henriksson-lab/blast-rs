// algo/blast/api: blast_setup_cxx.cpp, bioseq_extract_data_priv.cpp; objects/seqloc/Seq_loc.
#include <ncbi_pch.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objects/general/general__.hpp>
#include <serial/serial.hpp>
#include <serial/objistr.hpp>
#include <algo/blast/core/blast_util.h>
#include <algo/blast/core/gencode_singleton.h>
#include <../src/algo/blast/api/blast_setup.hpp>
#include <../src/algo/blast/api/bioseq_extract_data_priv.hpp>
#include <algo/blast/api/blast_aux.hpp>
#include <../src/algo/blast/api/blast_objmgr_priv.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <mutex>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);
USING_SCOPE(blast);

static thread_local string s_Result;

static void s_Hex(const char* name, const Uint1* p, size_t n)
{
    char b[3];
    s_Result += name;
    s_Result += ' ';
    for (size_t i = 0; i < n; i++) { snprintf(b, 3, "%02x", p[i]); s_Result += b; }
    s_Result += '\n';
}
static void s_Int(Int8 v) { s_Result += NStr::Int8ToString(v) + ' '; }
static void s_Error(const CException& e) { s_Result += string("throw ") + e.GetType() + " " + e.GetMsg() + "\n"; }

// Bioseqs with a part of each sequence, a strand and masks.
class CSource : public CBlastQuerySourceBioseqSet
{
public:
    struct SPart { int strand; CRef<CSeq_loc> loc; CRef<CSeq_loc> mask; TMaskedQueryRegions regions; };
    CSource(const CBioseq_set& s, bool prot, const vector<SPart>& parts) : CBlastQuerySourceBioseqSet(s, prot), m_Parts(parts) {}
    ENa_strand GetStrand(int i) const override { return ENa_strand(m_Parts[i].strand); }
    CConstRef<CSeq_loc> GetSeqLoc(int i) const override { return m_Parts[i].loc; }
    CConstRef<CSeq_loc> GetMask(int i) override { return m_Parts[i].mask; }
    TMaskedQueryRegions GetMaskedRegions(int i) override { return m_Parts[i].regions; }
    vector<SPart> m_Parts;
};

// The structures of the core for these queries or subjects.
static void s_Setup(IBlastQuerySource& source, int prog, int strand, int subjects)
{
    BlastQueryInfo* qinfo = NULL;
    BLAST_SequenceBlk* blk = NULL;
    vector<BLAST_SequenceBlk*> subj;
    TSearchMessages messages;
    try {
        EBlastProgramType program = EBlastProgramType(prog);
        if (!subjects) {
            SetupQueryInfo_OMF(source, program, ENa_strand(strand), &qinfo);
            int buflen = QueryInfo_GetSeqBufLen(qinfo);
            try { SetupQueries_OMF(source, qinfo, &blk, program, ENa_strand(strand), messages); }
            catch (const CException& e) { s_Error(e); }
            s_Int(qinfo->first_context); s_Int(qinfo->last_context); s_Int(qinfo->num_queries); s_Int(qinfo->max_length); s_Int(qinfo->min_length);
            s_Result += "\n";
            for (int i = 0; i <= qinfo->last_context; i++) {
                const BlastContextInfo& c = qinfo->contexts[i];
                s_Int(c.query_offset); s_Int(c.query_length); s_Int(c.query_index); s_Int(c.frame); s_Int(c.is_valid); s_Int(c.segment_flags);
                if (blk && blk->lcase_mask)
                    for (BlastSeqLoc* s = blk->lcase_mask->seqloc_array[i]; s; s = s->next) { s_Int(s->ssr->left); s_Int(s->ssr->right); }
                s_Result += "\n";
            }
            if (blk && blk->sequence_start) { s_Int(blk->length); s_Hex("query", blk->sequence_start, buflen); }
            ITERATE (TSearchMessages, it, messages) {
                s_Result += it->GetQueryId() + ": ";
                ITERATE (TQueryMessages, m, *it) s_Result += (*m)->GetMessage() + "\n";
            }
        } else {
            unsigned longest = 0;
            SetupSubjects_OMF(source, program, &subj, &longest);
            s_Int(longest);
            ITERATE (vector<BLAST_SequenceBlk*>, it, subj) {
                const BLAST_SequenceBlk& b = **it;
                s_Int(b.length); s_Int(b.num_seq_ranges); s_Int(b.mask_type);
                for (unsigned i = 0; i < b.num_seq_ranges; i++) { s_Int(b.seq_ranges[i].left); s_Int(b.seq_ranges[i].right); }
                bool na = Blast_SubjectIsNucleotide(program);
                bool sentinels = program != eBlastTypeTblastn && program != eBlastTypePsiTblastn && program != eBlastTypeTblastx;
                if (b.sequence_start) s_Hex("subject", b.sequence_start, b.length + (sentinels ? 2 : 0));
                if (b.sequence && na) s_Hex("compressed", b.sequence, b.length / 4 + 1);
            }
        }
    }
    catch (const CException& e) { s_Error(e); }
    BlastQueryInfoFree(qinfo);
    BlastSequenceBlkFree(blk);
    ITERATE (vector<BLAST_SequenceBlk*>, it, subj) BlastSequenceBlkFree(*it);
}

static void s_Init()
{
    static once_flag init;
    call_once(init, [] {
        GenCodeSingletonInit();
        for (int i = 1; i < 40; i++) {
            TAutoUint1ArrayPtr c = FindGeneticCode(i);
            if (c.get()) GenCodeSingletonAdd(i, c.get());
        }
    });
}

// spec: "program strand_option is_protein subjects"; then for each Bioseq "strand from to mask_type frame from to frame from to ...";
// mask_type 0: none, 1: Seq-interval, 2: Packed-seqint, 3: Seq-loc-mix. Without lines for Bioseqs the class is used as it is.
extern "C" const char* cxx_setup(const char* spec, const char* asn, size_t len, size_t* n)
{
    s_Result.erase();
    s_Init();
    try {
        CBioseq_set bss;
        unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
        *in >> bss;
        istringstream is(spec);
        string l;
        getline(is, l);
        istringstream head(l);
        int prog, strand, prot, subjects;
        head >> prog >> strand >> prot >> subjects;
        vector<CSource::SPart> parts;
        while (getline(is, l)) {
            istringstream p(l);
            CSource::SPart part;
            unsigned from, to;
            int type, frame;
            p >> part.strand >> from >> to >> type;
            CRef<CSeq_id> id_ref(new CSeq_id("lcl|x"));
            CSeq_id& id = *id_ref;
            part.loc.Reset(new CSeq_loc(id, from, to));
            if (type) part.mask.Reset(new CSeq_loc);
            while (p >> frame >> from >> to) {
                CRef<CSeq_interval> iv(new CSeq_interval(id, from, to));
                part.regions.push_back(CRef<CSeqLocInfo>(new CSeqLocInfo(iv, frame)));
                if (type == 1) part.mask->SetInt(*iv);
                else if (type == 2) part.mask->SetPacked_int().Set().push_back(iv);
                else if (type == 3) part.mask->SetMix().AddInterval(id, from, to);
            }
            parts.push_back(part);
        }
        unique_ptr<IBlastQuerySource> source;
        if (parts.empty()) source.reset(new CBlastQuerySourceBioseqSet(bss, prot != 0));
        else source.reset(new CSource(bss, prot != 0, parts));
        for (TSeqPos i = 0; i < source->Size(); i++) {
            s_Result += source->GetTitle(i) + "|";
            s_Int(source->GetSegmentInfo(i));
            try { s_Int(source->GetGeneticCodeId(i)); }
            catch (const CException& e) { s_Error(e); }
        }
        s_Setup(*source, prog, strand, subjects);
    }
    catch (const CException& e) { s_Error(e); }
    *n = s_Result.size();
    return s_Result.data();
}

// Id, strand, ends and total range of a Seq-loc.
extern "C" const char* cxx_seq_loc(const char* asn, size_t len, size_t* n)
{
    s_Result.erase();
    CSeq_loc loc;
    unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
    *in >> loc;
    const CSeq_id* id = loc.GetId();
    s_Result += id ? id->AsFastaString() : string("none");
    s_Result += " ";
#define TRY(x) try { s_Int(x); } catch (const CException& e) { s_Error(e); }
    TRY(loc.GetStrand())
    TRY(loc.IsReverseStrand())
    TRY(loc.IsSetStrand(eIsSetStrand_Any))
    TRY(loc.IsSetStrand(eIsSetStrand_All))
    TRY(loc.GetStart(eExtreme_Positional))
    TRY(loc.GetStart(eExtreme_Biological))
    TRY(loc.GetStop(eExtreme_Positional))
    TRY(loc.GetStop(eExtreme_Biological))
    TRY(loc.GetTotalRange().GetFrom())
    TRY(loc.GetTotalRange().GetToOpen())
    loc.FlipStrand();
    TRY(loc.GetStrand())
    *n = s_Result.size();
    return s_Result.data();
}

// The same through a scope. spec: "program strand_option subjects query_vector"; then for each sequence
// "index whole strand from to ignore_strand has_mask strand from to strand from to ...", where strand -1 is none.
extern "C" const char* cxx_setup_om(const char* spec, const char* asn, size_t len, size_t* n)
{
    s_Result.erase();
    s_Init();
    try {
        CRef<CSeq_entry> entry(new CSeq_entry);
        unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
        *in >> entry->SetSet();
        CRef<CScope> scope(new CScope(*CObjectManager::GetInstance()));
        scope->AddTopLevelSeqEntry(*entry);
        istringstream is(spec);
        string l;
        getline(is, l);
        istringstream head(l);
        int prog, strand, subjects, vec;
        head >> prog >> strand >> subjects >> vec;
        TSeqLocVector locs;
        CRef<CBlastQueryVector> queries_ref(new CBlastQueryVector);
        CBlastQueryVector& queries = *queries_ref;
        while (getline(is, l)) {
            istringstream p(l);
            int index, whole, st, ignore, has_mask;
            unsigned from, to;
            p >> index >> whole >> st >> from >> to >> ignore >> has_mask;
            CRef<CSeq_id> id_ref(new CSeq_id("lcl|s" + NStr::IntToString(index)));
            CSeq_id& id = *id_ref;
            CRef<CSeq_loc> loc(new CSeq_loc);
            if (whole) loc->SetWhole().Assign(id);
            else {
                loc->SetInt(*Ref(new CSeq_interval(id, from, to)));
                if (st >= 0) loc->SetInt().SetStrand(ENa_strand(st));
            }
            CRef<CSeq_loc> mask;
            if (has_mask) {
                mask.Reset(new CSeq_loc);
                mask->SetPacked_int();
                while (p >> st >> from >> to) {
                    CRef<CSeq_interval> iv(new CSeq_interval(id, from, to));
                    if (st >= 0) iv->SetStrand(ENa_strand(st));
                    if (has_mask == 1) mask->SetPacked_int().Set().push_back(iv);
                    else mask->SetInt(*iv);
                }
            }
            if (vec) queries.AddQuery(Ref(new CBlastSearchQuery(*loc, *scope, PackedSeqLocToMaskedQueryRegions(mask, EBlastProgramType(prog), ignore != 0))));
            else if (has_mask) locs.push_back(SSeqLoc(*loc, *scope, *mask, ignore != 0));
            else locs.push_back(SSeqLoc(*loc, *scope));
        }
        unique_ptr<CBlastQuerySourceOM> source;
        if (vec) source.reset(new CBlastQuerySourceOM(queries, EBlastProgramType(prog)));
        else source.reset(new CBlastQuerySourceOM(locs, EBlastProgramType(prog)));
        for (TSeqPos i = 0; i < source->Size(); i++) {
            s_Result += source->GetTitle(i) + "|" + source->GetSeqId(i)->AsFastaString() + " ";
            s_Int(source->GetGeneticCodeId(i)); s_Int(source->GetStrand(i));
            try { s_Int(source->GetLength(i)); }
            catch (const CException& e) { s_Error(e); }
            CConstRef<CSeq_loc> m = source->GetMask(i);
            if (m) s_Int(m->IsPacked_int() ? m->GetPacked_int().Get().size() : 100 + m->Which());
        }
        if (!vec) {
            CRef<CPacked_seqint> p = TSeqLocVector2Packed_seqint(locs);
            ITERATE (CPacked_seqint::Tdata, it, p->Get()) { s_Int((*it)->GetFrom()); s_Int((*it)->GetTo()); }
        }
        s_Setup(*source, prog, strand, subjects);
    }
    catch (const CException& e) { s_Error(e); }
    *n = s_Result.size();
    return s_Result.data();
}
