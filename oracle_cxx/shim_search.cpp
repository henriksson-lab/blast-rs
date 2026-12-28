// algo/blast/api: whole searches with CLocalBlast.
#include <ncbi_pch.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqalign/Seq_align_set.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <serial/serial.hpp>
#include <serial/objistr.hpp>
#include <algo/blast/api/local_blast.hpp>
#include <algo/blast/api/objmgr_query_data.hpp>
#include <algo/blast/api/objmgrfree_query_data.hpp>
#include <algo/blast/api/local_db_adapter.hpp>
#include <algo/blast/api/blast_options_handle.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);
USING_SCOPE(blast);

void s_Set(CBlastOptions& o, const string& n, const char* v);

static string s_Num(double v) { char b[40]; Uint8 x; memcpy(&x, &v, 8); snprintf(b, 40, "%016llx ", (unsigned long long)x); return b; }
static string s_Karlin(const Blast_KarlinBlk* k) { return k ? s_Num(k->Lambda) + s_Num(k->K) + s_Num(k->logK) + s_Num(k->H) : string("null "); }

static void s_Regions(ostream& os, const TMaskedQueryRegions& m)
{
    ITERATE (TMaskedQueryRegions, i, m) {
        const CSeq_interval& iv = (*i)->GetInterval();
        os << iv.GetId().AsFastaString() << " " << iv.GetFrom() << " " << iv.GetTo() << " " << (iv.IsSetStrand() ? int(iv.GetStrand()) : -1) << " " << (*i)->GetFrame() << "; ";
    }
}

static CRef<CBioseq_set> s_Read(CScope& scope, const char* asn, size_t len)
{
    CRef<CSeq_entry> entry(new CSeq_entry);
    unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
    *in >> entry->SetSet();
    if (!entry->GetSet().GetSeq_set().empty()) scope.AddTopLevelSeqEntry(*entry);
    return Ref(&entry->SetSet());
}

// Lines of spec: "T task", "S option value", "Q pattern", "D database mask_algorithm mask_type" or "J database_scan" (subject sequences),
// "N threads", "K kind" of query factory (0 TSeqLocVector, 1 CBlastQueryVector, 2 Bioseqs), "q index strand from to", "s index strand from to" (from -1: whole).
extern "C" const char* cxx_search(const char* spec, const char* qasn, size_t qlen, const char* sasn, size_t slen, size_t* n)
{
    static thread_local string s_Result;
    ostringstream os;
    try {
        CRef<CScope> scope(new CScope(*CObjectManager::GetInstance()));
        CRef<CBioseq_set> bioseqs = s_Read(*scope, qasn, qlen);
        s_Read(*scope, sasn, slen);
        CRef<CBlastOptionsHandle> h;
        TSeqLocVector queries, subjects;
        CRef<CBlastQueryVector> query_vector(new CBlastQueryVector);
        CRef<CSearchDatabase> db;
        int threads = 1, kind = 0, scan = 0;
        istringstream is(spec);
        string l;
        while (getline(is, l)) {
            istringstream w(l.substr(2));
            string a, b;
            switch (l[0]) {
            case 'T': h.Reset(CBlastOptionsFactory::CreateTask(l.substr(2))); break;
            case 'S': w >> a >> b; s_Set(h->SetOptions(), a, b.c_str()); break;
            case 'Q': h->SetOptions().SetPHIPattern(l.substr(2).c_str(), false); break;
            case 'D': {
                int algo, type;
                w >> a >> algo >> type;
                db.Reset(new CSearchDatabase(a, Blast_SubjectIsProtein(h->GetOptions().GetProgramType()) ? CSearchDatabase::eBlastDbIsProtein : CSearchDatabase::eBlastDbIsNucleotide));
                if (algo >= 0) db->SetFilteringAlgorithm(algo, ESubjectMaskingType(type));
                break;
            }
            case 'J': w >> scan; break;
            case 'N': w >> threads; break;
            case 'K': w >> kind; break;
            case 'q': case 's': {
                int index, strand, from, to;
                w >> index >> strand >> from >> to;
                CRef<CSeq_id> id(new CSeq_id("lcl|" + string(1, l[0]) + NStr::IntToString(index)));
                CRef<CSeq_loc> loc(new CSeq_loc);
                if (from < 0) loc->SetWhole().Assign(*id);
                else {
                    loc->SetInt(*Ref(new CSeq_interval(*id, from, to)));
                    if (strand >= 0) loc->SetInt().SetStrand(ENa_strand(strand));
                }
                if (l[0] == 's') subjects.push_back(SSeqLoc(*loc, *scope));
                else if (kind == 1) query_vector->AddQuery(Ref(new CBlastSearchQuery(*loc, *scope)));
                else queries.push_back(SSeqLoc(*loc, *scope));
                break;
            }
            default: abort();
            }
        }
        h->Validate();
        CRef<IQueryFactory> qf;
        if (kind == 0) qf.Reset(new CObjMgr_QueryFactory(queries));
        else if (kind == 1) qf.Reset(new CObjMgr_QueryFactory(*query_vector));
        else qf.Reset(new CObjMgrFree_QueryFactory(CConstRef<CBioseq_set>(bioseqs)));
        CRef<CLocalBlast> blast;
        if (db.NotEmpty()) blast.Reset(new CLocalBlast(qf, h, *db));
        else {
            CRef<IQueryFactory> sf(new CObjMgr_QueryFactory(subjects));
            blast.Reset(new CLocalBlast(qf, h, Ref(new CLocalDbAdapter(sf, CConstRef<CBlastOptionsHandle>(h), scan != 0))));
        }
        blast->SetNumberOfThreads(threads);
        CRef<CSearchResultSet> results = blast->Run();
        os << results->size() << " " << results->GetNumQueries() << " ";
        if (threads == 1) os << blast->GetNumExtensions();
        os << "\n";
        TSearchMessages messages = blast->GetSearchMessages();
        ITERATE (TSearchMessages, it, messages) {
            os << it->GetQueryId() << ": ";
            ITERATE (TQueryMessages, m, *it) os << (*m)->GetMessage() << "\n";
        }
        ITERATE (CSearchResultSet, it, *results) {
            const CSearchResults& r = **it;
            os << "query " << (r.GetSeqId() ? r.GetSeqId()->AsFastaString() : string("none")) << "\n";
            TQueryMessages errors = r.GetErrors(eBlastSevInfo);
            ITERATE (TQueryMessages, m, errors) os << (*m)->GetMessage() << "\n";
            TMaskedQueryRegions masks;
            r.GetMaskedQueryRegions(masks);
            s_Regions(os, masks);
            os << "\n";
            TSeqLocInfoVector subject_masks;
            r.GetSubjectMasks(subject_masks);
            ITERATE (TSeqLocInfoVector, m, subject_masks) { s_Regions(os, *m); os << "\n"; }
            CRef<CBlastAncillaryData> d = r.GetAncillaryData();
            if (d) os << s_Karlin(d->GetUngappedKarlinBlk()) << s_Karlin(d->GetGappedKarlinBlk()) << s_Karlin(d->GetPsiUngappedKarlinBlk()) << s_Karlin(d->GetPsiGappedKarlinBlk())
                       << (d->GetGumbelBlk() ? s_Num(d->GetGumbelBlk()->Lambda) : string("null ")) << d->GetSearchSpace() << " " << d->GetLengthAdjustment() << "\n";
            if (r.GetSeqAlign()) os << MSerial_AsnText << *r.GetSeqAlign();
        }
    }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    s_Result = os.str();
    *n = s_Result.size();
    return s_Result.data();
}
