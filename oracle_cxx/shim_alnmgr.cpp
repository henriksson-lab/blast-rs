// objtools/alnmgr: merging Dense-segs, and reading rows of the result.
#include <ncbi_pch.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqalign/Seq_align_set.hpp>
#include <objects/seqalign/Seq_align.hpp>
#include <objects/seqalign/Dense_seg.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objtools/alnmgr/alnmix.hpp>
#include <objtools/alnmgr/alnvec.hpp>
#include <serial/serial.hpp>
#include <serial/objistr.hpp>
#include <serial/objostr.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

static thread_local string s_Result;
static void s_Int(Int8 v) { s_Result += NStr::Int8ToString(v) + ' '; }
static void s_Error(const CException& e) { s_Result += string("throw ") + e.GetType() + " " + e.GetMsg() + "\n"; }

#define TRY(x) try { x; } catch (const CException& e) { s_Error(e); }

template<class T> static void s_Read(T& x, const char* asn, size_t len)
{
    unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
    *in >> x;
}
static void s_List(const CAlnMap::TSeqPosList& l) { for (TSeqPos x : l) s_Int(x); s_Result += "\n"; }
template<class R> static void s_Range(const R& r) { s_Int(r.GetFrom()); s_Int(r.GetTo()); }

// spec: "merge merge_flags add_flags anchor gap_char end_char gen_code", then operations "op a b c d"
extern "C" const char* cxx_alnmgr(const char* spec, const char* set_asn, size_t set_len, const char* aln_asn, size_t aln_len, size_t* n)
{
    s_Result.erase();
    try {
        istringstream in(spec);
        int merge, merge_flags, add_flags, anchor, gap_char, end_char, gen_code;
        in >> merge >> merge_flags >> add_flags >> anchor >> gap_char >> end_char >> gen_code;
        CRef<CSeq_entry> e(new CSeq_entry);
        s_Read(e->SetSet(), set_asn, set_len);
        CSeq_align_set alns;
        s_Read(alns, aln_asn, aln_len);
        CRef<CScope> scope(new CScope(*CObjectManager::GetInstance()));
        scope->AddTopLevelSeqEntry(*e);
        // Widths are not in the ASN.1: they are the score block's place in the spec, one line per alignment.
        NON_CONST_ITERATE(CSeq_align_set::Tdata, it, alns.Set()) {
            int w1, w2;
            in >> w1 >> w2;
            if (w1) {
                CDense_seg::TWidths& w = (*it)->SetSegs().SetDenseg().SetWidths();
                w.push_back(w1); w.push_back(w2);
            }
        }
        CConstRef<CDense_seg> ds(&alns.Get().front()->GetSegs().GetDenseg());
        CRef<CAlnMix> mix;
        if (merge) {
            mix.Reset(new CAlnMix(*scope));
            ITERATE(CSeq_align_set::Tdata, it, alns.Get()) TRY(mix->Add((*it)->GetSegs().GetDenseg(), add_flags))
            mix->Merge(merge_flags);
            ds.Reset(&mix->GetDenseg());
        }
        { ostringstream os; os << MSerial_AsnText << *ds; s_Result += os.str(); }
        if (ds->IsSetWidths()) for (auto w : ds->GetWidths()) s_Int(w);
        s_Result += "\n";
        CAlnVec v(*ds, *scope);
        if (gap_char) v.SetGapChar(gap_char);
        if (end_char) v.SetEndChar(end_char);
        if (gen_code) v.SetGenCode(gen_code);
        v.SetAaCoding(CSeq_data::e_Ncbieaa);
        if (anchor >= -1) v.SetAnchor(anchor);
        const int rows = v.GetNumRows();
        s_Int(rows); s_Int(v.GetNumSegs()); s_Int(v.GetAlnStop());
        s_Result += "\n";
        int op; long a, b, c, d;
        while (in >> op >> a >> b >> c >> d) {
            try {
                const int row = a % rows;
                const CAlnMap::ESearchDirection dir = CAlnMap::ESearchDirection(c % 5);
                const TSeqPos aln_pos = b % (v.GetAlnStop() + 3);
                switch (op) {
                case 0:
                    s_Range(v.GetSeqRange(row)); s_Range(v.GetSeqAlnRange(row)); s_Int(v.StrandSign(row)); s_Int(v.GetWidth(row));
                    s_Int(v.GetSeqAlnStart(row)); s_Int(v.GetSeqAlnStop(row)); break;
                case 1: s_Int(v.GetSeqPosFromAlnPos(row, aln_pos, dir, d % 2)); break;
                case 2: s_Int(v.GetAlnPosFromSeqPos(row, (v.GetSeqStart(row) + b % max(1u, v.GetSeqStop(row) - v.GetSeqStart(row) + 5)) - (v.GetSeqStart(row) > 1 ? 2 : 0), dir, d % 2)); break;
                case 3: s_Int(v.GetSeqPosFromSeqPos(d % rows, row, v.GetSeqStart(row) + b % max(1u, v.GetSeqStop(row) - v.GetSeqStart(row) + 1), dir, d % 2)); break;
                case 4: {
                    CAlnMap::TSignedRange r(TSignedSeqPos(aln_pos) - 2, TSignedSeqPos(aln_pos) - 2 + int(c));
                    CRef<CAlnMap::CAlnChunkVec> chunks = v.GetAlnChunks(row, r, d);
                    for (int i = 0; i < chunks->size(); i++) {
                        CConstRef<CAlnMap::CAlnChunk> k = (*chunks)[i];
                        s_Int(k->GetType()); s_Range(k->GetRange()); s_Range(k->GetAlnRange()); s_Int(k->IsGap()); s_Result += "/ ";
                    }
                    break;
                }
                case 5: {
                    string s;
                    v.GetAlnSeqString(s, row, CAlnMap::TSignedRange(aln_pos, aln_pos + c));
                    s_Result += s;
                    break;
                }
                case 6: {
                    string s;
                    CAlnMap::TSeqPosList l[5];
                    if (d % 2) v.GetWholeAlnSeqString(row, s, &l[0], &l[1], &l[2], b % 90, &l[3], &l[4]);
                    else v.GetWholeAlnSeqString(row, s);
                    s_Result += s + "\n";
                    for (auto& x : l) s_List(x);
                    break;
                }
                case 7: {
                    string s;
                    TSeqPos from = v.GetSeqStart(row), to = v.GetSeqStop(row);
                    s_Result += v.GetSeqString(s, row, from, to);
                    break;
                }
                case 8: s_Int(v.GetSeg(aln_pos)); break;
                case 9: {
                    const int seg = b % v.GetNumSegs();
                    s_Int(v.GetSegType(row, seg)); s_Int(v.GetStart(row, seg)); s_Int(v.GetStop(row, seg)); s_Int(v.GetLen(seg));
                    s_Int(v.GetSeqLen(row, seg)); s_Int(v.GetAlnStart(seg)); s_Int(v.GetAlnStop(seg)); s_Range(v.GetRange(row, seg));
                    break;
                }
                }
            } catch (const CException& e) { s_Error(e); }
            s_Result += "\n";
        }
    } catch (const CException& e) { s_Error(e); }
    *n = s_Result.size();
    return s_Result.data();
}
