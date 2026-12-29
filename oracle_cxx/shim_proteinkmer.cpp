// algo/blast/proteinkmer
#include <ncbi_pch.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqalign/Seq_align_set.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <serial/serial.hpp>
#include <serial/objistr.hpp>
#include <algo/blast/api/objmgr_query_data.hpp>
#include <algo/blast/api/local_db_adapter.hpp>
#include <algo/blast/api/blastp_kmer_options.hpp>
#include <algo/blast/proteinkmer/blastkmer.hpp>
#include <algo/blast/proteinkmer/blastkmeroptions.hpp>
#include <algo/blast/proteinkmer/blastkmerresults.hpp>
#include <algo/blast/proteinkmer/blastkmerindex.hpp>
#include <algo/blast/proteinkmer/blastkmerutils.hpp>
#include <algo/blast/proteinkmer/kblastapi.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);
USING_SCOPE(blast);

template<class C> static void s_List(ostream& os, const C& v) { for (auto i : v) os << i << " "; os << "\n"; }
static string s_Bits(double v) { char b[40]; Uint8 x; memcpy(&x, &v, 8); snprintf(b, 40, "%016llx", (unsigned long long)x); return b; }

static void s_Print(ostream& os, const TQueryMessages& messages)
{
    os << messages.GetQueryId() << ":\n";
    ITERATE (TQueryMessages, m, messages) os << (*m)->GetMessage() << "\n";
}

static void s_Utils(ostream& os, istream& w, const string& seq)
{
    int kmer, alphabet, chunk, hashes, samples;
    w >> kmer >> alphabet >> chunk >> hashes >> samples;
    vector<int> bad;
    for (int i; w >> i;) bad.push_back(i);
    vector<TSeqRange> ranges;
    os << BlastKmerBreakUpSequence(int(seq.size()), ranges, chunk) << " ";
    for (auto& i : ranges) os << i.GetFrom() << "-" << i.GetTo() << " ";
    os << "\n";
    for (auto& i : ranges) {
        s_List(os, BlastKmerGetKmerSet(seq, false, i, kmer, alphabet));
        s_List(os, BlastKmerGetKmerSet(seq, true, i, kmer, alphabet));
        s_List(os, BlastKmerGetKmerSet2(seq, i, kmer, alphabet, bad));
    }
    map<string, int> count, plus;
    for (int k = 0; k < 2; k++) {
        s_List(os, BlastKmerGetKmerSetStats(seq, kmer, count, plus, alphabet, k == 0));
        for (auto& i : count) os << i.first << "=" << i.second << " ";
        for (auto& i : plus) os << i.first << "=" << i.second << " ";
        os << "\n";
    }
    vector<uint32_t> a(hashes), b(hashes);
    GetRandomNumbers(a.data(), b.data(), hashes);
    s_List(os, a);
    s_List(os, b);
    vector<vector<int> > k;
    GetKValues(k, 2, samples, hashes);
    for (auto& i : k) s_List(os, i);
    for (int which = 0; which < 3; which++) {
        vector<vector<uint32_t> > hash, lsh;
        bool found = which < 2 ? minhash_query(seq, hash, hashes, a.data(), b.data(), which, kmer, alphabet, chunk) : minhash_query2(seq, hash, kmer, hashes, alphabet, bad, chunk);
        os << found << "\n";
        for (auto& i : hash) s_List(os, i);
        if (which == 0) get_LSH_hashes(hash, lsh, hashes / 2, 2);
        if (which == 1) get_LSH_hashes2(hash, lsh, 2, samples, k);
        if (which == 2) get_LSH_hashes5(hash, lsh, hashes, 2);
        for (auto& i : lsh) s_List(os, i);
        if (hash.size() > 1) os << BlastKmerGetDistance(hash[0], hash[1]) << "\n";
    }
}

static void s_File(ostream& os, const string& name)
{
    CMinHashFile f(name);
    os << f.GetVersion() << " " << f.GetNumSeqs() << " " << f.GetNumHashes() << " " << f.GetSegStatus() << " " << f.GetKmerSize() << " " << f.GetRows() << " " << f.GetDataWidth() << " "
       << f.GetAlphabet() << " " << f.GetLSHSize() << " " << f.GetLSHStart() << " " << f.GetLSHMatchEnd() << " " << f.GetChunkSize() << " " << f.GetNumSignatures() << "\n";
    vector<int> bad;
    f.GetBadMers(bad);
    s_List(os, bad);
    for (int i = 0; i < 2 * f.GetNumHashes(); i++) os << f.GetRandomNumbers()[i] << " ";
    for (int i = 0; i < 2 * f.GetSegStatus() && f.GetVersion() == 2; i++) os << int(f.GetKValues()[i]) << " ";
    os << "\n";
    for (int i = 0; i < f.GetNumSignatures(); i++) {
        vector<uint32_t> hits;
        int oid;
        f.GetMinHits(i, oid, hits);
        os << oid << ": ";
        s_List(os, hits);
        if (f.GetDataWidth() == 4) os << f.GetMinHits(i)[1] << "\n";
    }
}

// Spec: "U kmer alphabet chunk hashes samples bad_mers..." with a sequence in data; "B db kmer hashes samples compress alphabet version chunk threads";
// "V db"; "F index"; and with a Bioseq-set in data "S db thresh min_hits targets threads kind(0 none, 1 GI list, 2 negative) kmerfile gis..." or "K ..." for the blastp search
extern "C" const char* cxx_kmer(const char* spec, const char* data, size_t len, size_t* n)
{
    static thread_local string s_Result;
    ostringstream os;
    try {
        istringstream w(spec);
        string op, db;
        w >> op;
        if (op == "U") s_Utils(os, w, string(data, len));
        else w >> db;
        if (op == "F") s_File(os, db);
        if (op == "B") {
            int kmer, hashes, samples, compress, alphabet, version, chunk, threads;
            w >> kmer >> hashes >> samples >> compress >> alphabet >> version >> chunk >> threads;
            CBlastKmerBuildIndex(Ref(new CSeqDB(db, CSeqDB::eProtein)), kmer, hashes, samples, compress, alphabet, version, chunk).Build(threads);
        }
        if (op == "V") {
            string msg;
            os << BlastKmerVerifyIndex(Ref(new CSeqDB(db, CSeqDB::eProtein)), msg);
            os << " " << msg << "\n";
        }
        if (op == "S" || op == "K") {
            double thresh;
            int min_hits, targets, threads, kind, gi;
            string file;
            w >> thresh >> min_hits >> targets >> threads >> kind >> file;
            CRef<CSeqDBGiList> list(new CSeqDBGiList);
            CRef<CSeqDBNegativeList> negative(new CSeqDBNegativeList);
            while (w >> gi) { list->AddGi(GI_FROM(int, gi)); negative->AddGi(GI_FROM(int, gi)); }
            CRef<CScope> scope(new CScope(*CObjectManager::GetInstance()));
            CRef<CSeq_entry> entry(new CSeq_entry);
            unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, data, len));
            *in >> entry->SetSet();
            scope->AddTopLevelSeqEntry(*entry);
            TSeqLocVector queries;
            for (auto& e : entry->GetSet().GetSeq_set()) {
                CRef<CSeq_loc> loc(new CSeq_loc);
                loc->SetWhole().Assign(*e->GetSeq().GetId().front());
                queries.push_back(SSeqLoc(*loc, *scope));
            }
            if (op == "S") {
                CRef<CBlastKmerOptions> opts(new CBlastKmerOptions);
                opts->SetThresh(thresh);
                opts->SetMinHits(min_hits);
                opts->SetNumTargetSeqs(targets);
                CBlastKmer search(queries, opts, Ref(new CSeqDB(db, CSeqDB::eProtein)), file == "-" ? string() : file);
                search.SetNumberOfThreads(threads);
                if (kind == 1) search.SetGiListLimit(list);
                if (kind == 2) search.SetGiListLimit(negative);
                CRef<CBlastKmerResultsSet> results = search.RunSearches();
                for (size_t i = 0; i < results->GetNumQueries(); i++) {
                    const CBlastKmerResults& q = (*results)[i];
                    const BlastKmerStats& s = q.GetStats();
                    os << "query " << q.GetSeqId()->AsFastaString() << " " << s.hit_count << " " << s.jd_count << " " << s.jd_oid_count << " " << s.oids_considered << " " << s.total_matches << " " << s.num_sequences
                       << " " << q.HasErrors() << q.HasWarnings() << " " << ((*results)[*q.GetSeqId()].GetPointer() == &q) << "\n";
                    s_Print(os, q.GetErrors(eBlastSevInfo));
                    for (auto& j : q.GetScores()) os << "hit " << s_Bits(j.second) << " " << j.first->AsFastaString() << "\n";
                }
            } else {
                CRef<CBlastpKmerOptionsHandle> h(new CBlastpKmerOptionsHandle);
                h->SetThresh(thresh);
                h->SetMinHits(min_hits);
                h->SetCandidateSeqs(targets);
                CBlastKmerSearch search(CRef<IQueryFactory>(new CObjMgr_QueryFactory(queries)), h, Ref(new CLocalDbAdapter(CSearchDatabase(db, CSearchDatabase::eBlastDbIsProtein))));
                if (kind == 1) search.SetGiListLimit(list);
                if (kind == 2) search.SetGiListLimit(negative);
                CRef<CSearchResultSet> results = search.Run();
                os << results->size() << " " << results->GetNumQueries() << " " << int(results->GetResultType()) << " " << h->GetDbLength() << "\n";
                ITERATE (CSearchResultSet, it, *results) {
                    const CSearchResults& q = **it;
                    os << "query " << q.GetSeqId()->AsFastaString() << "\n";
                    s_Print(os, q.GetErrors(eBlastSevInfo));
                    if (q.GetAncillaryData()) os << q.GetAncillaryData()->GetSearchSpace() << " " << q.GetAncillaryData()->GetLengthAdjustment() << "\n";
                    if (q.GetSeqAlign()) os << MSerial_AsnText << *q.GetSeqAlign();
                }
            }
        }
    }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    s_Result = os.str();
    *n = s_Result.size();
    return s_Result.data();
}
