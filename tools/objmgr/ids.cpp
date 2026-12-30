// Prints which sequence each id finds, for tools/objmgr/ids.py: ids QUERIES ENTRY... (text ASN.1). The Rust version is examples/id_match.rs.
#include <ncbi_pch.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objmgr/seq_entry_handle.hpp>
#include <objmgr/util/sequence.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqloc/Seq_id.hpp>
#include <serial/objistrasn.hpp>
#include <serial/serial.hpp>
#include <sys/mman.h>

// Ids that match equally well are in the order of their addresses: this makes it the order in which they were made.
static char* s_Next;
void* operator new(size_t size) {
    if (!s_Next) s_Next = (char*)mmap(0, size_t(1) << 36, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANON | MAP_NORESERVE, -1, 0);
    return __atomic_fetch_add(&s_Next, (size + 31) & ~size_t(15), __ATOMIC_RELAXED);
}
void operator delete(void*) noexcept {}
void operator delete(void*, size_t) noexcept {}

USING_NCBI_SCOPE;
USING_SCOPE(objects);

template <class F> static void Attempt(const char* what, F f) {
    cout << " " << what << " ";
    try { f(); } catch (CException& e) { cout << "failed: " << e.GetMsg(); }
}

int main(int, char** argv) {
    CScope scope(*CObjectManager::GetInstance());
    vector<CSeq_entry_Handle> entries;
    for (char** p = argv + 2; *p; ++p) {
        CRef<CSeq_entry> entry(new CSeq_entry);
        CNcbiIfstream is(*p);
        CObjectIStreamAsn in(is);
        in >> *entry;
        entries.push_back(scope.AddTopLevelSeqEntry(*entry));
    }
    CNcbiIfstream is(argv[1]);
    CObjectIStreamAsn in(is);
    CBioseq queries;
    in >> queries;
    for (auto& id : queries.GetId()) {
        cout << id->AsFastaString();
        auto length = [&](const CBioseq_Handle& bh) { if (bh) cout << bh.GetBioseqLength(); else cout << "none"; };
        Attempt("scope", [&] { length(scope.GetBioseqHandle(*id)); });
        for (auto& entry : entries) Attempt("entry", [&] { length(scope.GetBioseqHandleFromTSE(*id, entry)); });
        Attempt("same", [&] { for (auto& id2 : queries.GetId()) cout << sequence::IsSameBioseq(*id, *id2, &scope); });
        cout << endl;
    }
}
