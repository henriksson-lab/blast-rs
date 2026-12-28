// objtools/data_loaders/blastdb: sequences of a database through a scope.
#include <ncbi_pch.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objmgr/seq_vector.hpp>
#include <objmgr/seq_map.hpp>
#include <objmgr/bioseq_handle.hpp>
#include <objects/seq/seq__.hpp>
#include <objects/seqloc/seqloc__.hpp>
#include <objtools/data_loaders/blastdb/bdbloader.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

static thread_local string s_Result;

// spec: "from to" for each part to read. The scope and the loader are kept for the next id.
extern "C" const char* cxx_loader(const char* db, int seqtype, int by_handle, const char* id, const char* spec, size_t* n)
{
    s_Result.erase();
    static thread_local map<string, CRef<CScope> > scopes;
    try {
        CRef<CScope>& scope = scopes[string(db) + char('0' + seqtype) + char('0' + by_handle)];
        if (scope.Empty()) {
            CRef<CObjectManager> om = CObjectManager::GetInstance();
            CBlastDbDataLoader::TRegisterLoaderInfo info;
            if (by_handle) {
                CRef<CSeqDB> h(new CSeqDB(db, seqtype ? CSeqDB::eProtein : CSeqDB::eNucleotide));
                info = CBlastDbDataLoader::RegisterInObjectManager(*om, h, by_handle == 1, CObjectManager::eNonDefault);
            } else {
                info = CBlastDbDataLoader::RegisterInObjectManager(*om, db, seqtype ? CBlastDbDataLoader::eProtein : CBlastDbDataLoader::eNucleotide, true, CObjectManager::eNonDefault);
            }
            string name = info.GetLoader()->GetName();
            s_Result += name.substr(name.find(db)) + " ";
            CRef<CScope> s(new CScope(*om));
            s->AddDataLoader(name);
            scope = s;
        }
        CSeq_id sid(id);
        s_Result += NStr::UIntToString(scope->GetSequenceLength(sid)) + " ";
        CBioseq_Handle bh = scope->GetBioseqHandle(sid);
        if (!bh) { s_Result += "unknown"; *n = s_Result.size(); return s_Result.data(); }
        ITERATE (CBioseq::TId, it, bh.GetBioseqCore()->GetId()) s_Result += (*it)->AsFastaString() + " ";
        s_Result += NStr::IntToString(bh.GetInst_Repr()) + " " + NStr::IntToString(bh.GetInst_Mol()) + " " + NStr::UIntToString(bh.GetBioseqLength()) + " " + NStr::NumericToString(bh.GetSeqMap().GetSegmentsCount()) + "\n";
        if (bh.CanGetDescr())
            ITERATE (CSeq_descr::Tdata, it, bh.GetDescr().Get())
                s_Result += NStr::IntToString((*it)->Which()) + ((*it)->IsTitle() ? (*it)->GetTitle() : string()) + "\n";
        CSeqVector v = bh.GetSeqVector(CBioseq_Handle::eCoding_Iupac);
        istringstream is(spec);
        TSeqPos from, to;
        while (is >> from >> to) {
            string s;
            v.GetSeqData(from, to, s);
            s_Result += s + "\n";
            if (from < v.size()) s_Result += char(v[from]);
        }
        v = bh.GetSeqVector(CBioseq_Handle::eCoding_Ncbi, eNa_strand_minus);
        string s;
        v.GetSeqData(0, min(v.size(), TSeqPos(3000)), s);
        ITERATE (string, c, s) s_Result += NStr::IntToString(int(*c)) + " ";
    }
    catch (const CException& e) { s_Result += string("throw ") + e.GetType() + " " + e.GetMsg() + "\n"; }
    *n = s_Result.size();
    return s_Result.data();
}
