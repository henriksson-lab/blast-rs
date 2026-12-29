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
#include <algo/blast/api/blast_aux.hpp>
#include <algo/blast/api/bl2seq.hpp>
#include <algo/blast/api/psiblast.hpp>
#include <algo/blast/api/psibl2seq.hpp>
#include <algo/blast/api/psiblast_options.hpp>
#include <algo/blast/api/deltablast.hpp>
#include <algo/blast/api/deltablast_options.hpp>
#include <algo/blast/api/rpsblast_local.hpp>
#include <algo/blast/api/seedtop.hpp>
#include <objects/scoremat/PssmWithParameters.hpp>
#include <objects/scoremat/Pssm.hpp>
#include <objects/scoremat/PssmFinalData.hpp>
#include <objtools/data_loaders/blastdb/bdbloader.hpp>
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

static void s_Print(ostream& os, const TSearchMessages& messages)
{
    ITERATE (TSearchMessages, it, messages) {
        os << it->GetQueryId() << ": ";
        ITERATE (TQueryMessages, m, *it) os << (*m)->GetMessage() << "\n";
    }
}

static void s_Print(ostream& os, const CSearchResultSet& results)
{
    ITERATE (CSearchResultSet, it, results) {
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

static void s_Print(ostream& os, const CPssmWithParameters& pssm) { os << MSerial_AsnText << pssm; }

static CRef<IQueryFactory> s_Factory(TSeqLocVector v) { return CRef<IQueryFactory>(new CObjMgr_QueryFactory(v)); }

// "M mode ...": the other classes that search
static void s_Mode(ostream& os, const string& mode, istream& w, CRef<CBlastOptionsHandle> h, CRef<IQueryFactory> qf, const TSeqLocVector& queries, const TSeqLocVector& subjects,
                   CRef<CBlastQueryVector> query_vector, CRef<CSearchDatabase> db, CRef<CScope> scope, CRef<CBioseq_set> bioseqs, int threads, int scan)
{
    if (mode == "bl2seq") {
        CBl2Seq blast(queries, subjects, *h, scan != 0);
        TSeqAlignVector aligns = blast.Run();
        s_Print(os, *blast.RunEx());
        TSearchMessages messages;
        blast.GetMessages(messages);
        s_Print(os, messages);
        ITERATE (TSeqAlignVector, a, aligns) os << MSerial_AsnText << **a;
        CSearchResultSet::TAncillaryVector ancillary;
        blast.GetAncillaryResults(ancillary);
        os << ancillary.size() << " " << (blast.GetDiagnostics() ? blast.GetDiagnostics()->ungapped_stat->init_extends : -1) << " " << blast.GetFilteredQueryRegions().size() << "\n";
        return;
    }
    if (mode == "rps") {
        string name;
        w >> name;
        s_Print(os, *CLocalRPSBlast(query_vector, name, h, threads).Run());
        os << h->GetOptions().GetGapOpeningCost() << " " << h->GetOptions().GetDbLength() << " " << h->GetOptions().GetDbSeqNum() << "\n";
        return;
    }
    CRef<CLocalDbAdapter> adapter;
    if (db.NotEmpty()) adapter.Reset(new CLocalDbAdapter(*db));
    else adapter.Reset(new CLocalDbAdapter(s_Factory(subjects), CConstRef<CBlastOptionsHandle>(h), scan != 0));
    if (mode == "seedtop") {
        string pattern;
        w >> pattern;
        CSeedTop::TSeedTopResults hits = CSeedTop(pattern).Run(adapter);
        ITERATE (CSeedTop::TSeedTopResults, it, hits) os << MSerial_AsnText << **it;
        return;
    }
    if (mode == "delta") {
        string name;
        w >> name;
        CRef<CLocalDbAdapter> domains(new CLocalDbAdapter(CSearchDatabase(name, CSearchDatabase::eBlastDbIsProtein)));
        CDeltaBlast delta(qf, adapter, domains, CConstRef<CDeltaBlastOptionsHandle>(dynamic_cast<CDeltaBlastOptionsHandle*>(&*h)));
        delta.SetNumberOfThreads(threads);
        CRef<CSearchResultSet> results = delta.Run();
        s_Print(os, *delta.GetDomainResults());
        s_Print(os, *results);
        for (size_t i = 0; i < delta.GetDomainResults()->size(); i++) s_Print(os, *delta.GetPssm(int(i)));
        return;
    }
    // psi: iterations, then what to do with the last PSSM: 1 search with it, as given; 2 without its scores; 3 the nucleotide database na5
    int iterations, last;
    w >> iterations >> last;
    CRef<CPSIBlastOptionsHandle> psi_opts(dynamic_cast<CPSIBlastOptionsHandle*>(&*h));
    if (db.NotEmpty()) {
        string name = CBlastDbDataLoader::RegisterInObjectManager(*CObjectManager::GetInstance(), db->GetDatabaseName(), CBlastDbDataLoader::eProtein, true, CObjectManager::eNonDefault).GetLoader()->GetName();
        scope->AddDataLoader(name);
    }
    CRef<CPssmWithParameters> pssm;
    auto next = [&](const CSearchResults& r) {
        if (!r.HasAlignments()) return false;
        CPSIDiagnosticsRequest diags(PSIDiagnosticsRequestNewEx(true));
        pssm = PsiBlastComputePssmFromAlignment(bioseqs->GetSeq_set().front()->GetSeq(), r.GetSeqAlign(), scope, *psi_opts, r.GetAncillaryData(), diags);
        s_Print(os, *pssm);
        return true;
    };
    if (db.NotEmpty()) {
        CPsiBlast psi(qf, adapter, psi_opts);
        psi.SetNumberOfThreads(threads);
        for (int i = 0; i < iterations; i++) {
            CRef<CSearchResultSet> results = psi.Run();
            s_Print(os, *results);
            if (!next((*results)[0])) return;
            psi.SetPssm(pssm);
        }
    } else {
        CRef<CSearchResultSet> results = CPsiBl2Seq(qf, s_Factory(subjects), CConstRef<CBlastProteinOptionsHandle>(psi_opts)).Run();
        s_Print(os, *results);
        if (!next((*results)[0])) return;
    }
    if (last == 2) pssm->SetPssm().ResetFinalData();
    CRef<CSearchResultSet> results;
    if (last == 3) {
        psi_opts.Reset(dynamic_cast<CPSIBlastOptionsHandle*>(CBlastOptionsFactory::CreateTask("psitblastn")));
        psi_opts->SetOptions().SetCompositionBasedStats(eNoCompositionBasedStats); // as the program does; otherwise it crashes
        results = CPsiBlast(pssm, CRef<CLocalDbAdapter>(new CLocalDbAdapter(CSearchDatabase("na5", CSearchDatabase::eBlastDbIsNucleotide))), psi_opts).Run();
    }
    else if (db.NotEmpty()) results = CPsiBlast(pssm, adapter, psi_opts).Run();
    else results = CPsiBl2Seq(pssm, adapter, psi_opts).Run();
    s_Print(os, *results);
    s_Print(os, *pssm);
}

// Lines of spec: "T task", "S option value", "Q pattern", "D database mask_algorithm mask_type" or "J database_scan" (subject sequences),
// "N threads", "K kind" of query factory (0 TSeqLocVector, 1 CBlastQueryVector, 2 Bioseqs), "q index strand from to [from to of user's masks]", "s index strand from to" (from -1: whole).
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
        string l, mode;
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
            case 'M': mode = l.substr(2); break;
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
                CRef<CSeq_loc> mask;
                while (w >> from >> to) {
                    if (!mask) mask.Reset(new CSeq_loc);
                    mask->SetPacked_int().AddInterval(*id, from, to);
                }
                if (l[0] == 's') subjects.push_back(SSeqLoc(*loc, *scope));
                else if (kind == 1) query_vector->AddQuery(Ref(new CBlastSearchQuery(*loc, *scope, PackedSeqLocToMaskedQueryRegions(mask, h->GetOptions().GetProgramType()))));
                else if (mask) queries.push_back(SSeqLoc(*loc, *scope, *mask));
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
        if (!mode.empty()) {
            istringstream w(mode);
            w >> mode;
            s_Mode(os, mode, w, h, qf, queries, subjects, query_vector, db, scope, bioseqs, threads, scan);
            s_Result = os.str();
            *n = s_Result.size();
            return s_Result.data();
        }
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
        s_Print(os, blast->GetSearchMessages());
        s_Print(os, *results);
    }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    s_Result = os.str();
    *n = s_Result.size();
    return s_Result.data();
}
