// Prints titles, features found on each sequence, overlaps and best genes for Seq-entries in text ASN.1.
// The Rust version is examples/feature_dump.rs; tools/features/cmp.py compares them.
#include <random>
#include <algorithm>
#include <objmgr/impl/tse_info.hpp>
#include <ncbi_pch.hpp>
#include <corelib/ncbiapp.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objmgr/bioseq_ci.hpp>
#include <objmgr/feat_ci.hpp>
#include <objmgr/util/sequence.hpp>
#include <objmgr/util/feature.hpp>
#include <objmgr/util/create_defline.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seq/Seq_ext.hpp>
#include <objects/seq/Seg_ext.hpp>
#include <objects/seq/Delta_ext.hpp>
#include <objects/seq/Delta_seq.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objects/seqloc/Seq_loc_mix.hpp>
#include <serial/serial.hpp>
#include <serial/objostr.hpp>
#include <serial/objistrasn.hpp>
#include <objmgr/impl/data_source.hpp>
#include <objmgr/impl/scope_info.hpp>
#include <objmgr/impl/scope_impl.hpp>
#include <objtools/data_loaders/genbank/reader_snp.hpp>
#include <csignal>
#include <execinfo.h>
#include <unistd.h>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

// The object manager has entries in the order of their addresses. With SHUFFLE=seed, the next object of this size gets a random one.
static void Shuffle(size_t size) {
    static const char* seed = getenv("SHUFFLE");
    if (!seed) return;
    static mt19937 r(atoi(seed));
    vector<void*> blocks;
    for (int i = 0; i < 400; ++i) blocks.push_back(malloc(size + r() % 16));
    shuffle(blocks.begin(), blocks.end(), r);
    for (size_t i = 0; i < 100; ++i) free(blocks[i]);
}

// AddTopLevelSeqEntry, as the GenBank loader does it for tables of variations (compile with -fno-access-control)
static CSeq_entry_Handle AddWithTables(CScope& scope, CSeq_entry& e, CTSE_SetObjectInfo& info) {
    CRef<CTSE_Info> tse(new CTSE_Info);
    tse->SetSeq_entry(e, &info);
    CScope_Impl& impl = scope.GetImpl();
    CRef<CDataSource_ScopeInfo> ds = impl.GetEditDS(9);
    CTSE_Lock lock = ds->GetDataSource().AddStaticTSE(tse);
    impl.x_ClearCacheOnNewData(*lock);
    return CSeq_entry_Handle(*lock, *ds->GetTSE_Lock(lock));
}

template <class F> void Try(const char* what, F f) {
    try {
        f();
    } catch (CException& e) {
        cout << what << " failed: " << e.GetMsg() << "\n";
        if (getenv("BACKTRACE") && e.GetStackTrace()) e.GetStackTrace()->Write(cerr);
    } catch (exception& e) {
        cout << what << " failed\n";
    }
}

// A feature from a table can be without data
static string Asn(const CSeq_feat& f) {
    ostringstream out;
    try {
        if (f.GetData().Which()) {
            out << MSerial_AsnText << f;
        } else {
            CSeq_feat copy;
            copy.Assign(f, eShallow);
            CRef<CSeqFeatData> data(new CSeqFeatData);
            data->SetComment();
            copy.SetData(*data);
            out << "no data " << MSerial_AsnText << copy;
        }
    } catch (CException& e) {
        return "cannot be written" + (getenv("MESSAGES") ? ": " + e.GetMsg() : string()) + "\n";
    }
    return out.str();
}

// Shows where the original crashes, with BACKTRACE in the environment
static void Crashed(int) {
    void* a[40];
    backtrace_symbols_fd(a, backtrace(a, 40), 2);
    _exit(139);
}

int main(int argc, const char** argv) {
    if (getenv("BACKTRACE")) {
        signal(SIGSEGV, Crashed);
        CException::SetStackTraceLevel(eDiag_Trace);
    }
    cout << unitbuf;
    if (!getenv("MESSAGES")) SetDiagPostLevel(eDiag_Fatal);
    CRef<CObjectManager> om = CObjectManager::GetInstance();
    CScope scope(*om);
    vector<CSeq_entry_Handle> entries;
    for (int i = 1; i < argc; ++i) {
        CNcbiIfstream in(argv[i]);
        CRef<CSeq_entry> e(new CSeq_entry);
        CRef<CTSE_SetObjectInfo> info(new CTSE_SetObjectInfo);
        if (getenv("SNP")) {
            CObjectIStreamAsn obj_in(in);
            CSeq_annot_SNP_Info_Reader::Parse(obj_in, *e, *info);
        } else {
            in >> MSerial_AsnText >> *e;
        }
        // entries and ids
        Shuffle(sizeof(CTSE_Info));
        for (size_t size = 16; size <= 2048; size += 16) Shuffle(size);
        Try("entry", [&] { entries.push_back(getenv("SNP") ? AddWithTables(scope, *e, *info) : scope.AddTopLevelSeqEntry(*e)); });
    }
    // for all titles, but a new one after an exception
    unique_ptr<sequence::CDeflineGenerator> shared(new sequence::CDeflineGenerator);
    for (auto& seh : entries) {
        for (CBioseq_CI it(seh); it; ++it) {
            CBioseq_Handle bh = *it;
            cout << "== " << bh.GetSeqId()->AsFastaString() << "\n";
            for (int flags : {0, 1, 3, 4, 8, 16, 256}) {
                Try("title", [&] { string s = sequence::CDeflineGenerator().GenerateDefline(bh, flags); cout << flags << " " << s << "\n"; });
            }
            Try("old title", [&] { string s = sequence::GetTitle(bh); cout << "old " << s << "\n"; });
            bool ok = false;
            Try("title", [&] { string s = shared->GenerateDefline(bh, 1); cout << "shared " << s << "\n"; ok = true; });
            if (!ok) shared.reset(new sequence::CDeflineGenerator);
            vector<CMappedFeat> feats;
            for (int mode = 0; mode < 7; ++mode) {
                SAnnotSelector sel;
                sel.SetAnnotType(CSeq_annot::C_Data::e_Ftable);
                if (mode == 1) sel.SetResolveAll();
                if (mode == 2) sel.SetResolveAll().SetAdaptiveDepth();
                if (mode == 3) sel.SetResolveAll().SetOverlapTotalRange();
                if (mode == 4) sel.SetResolveNone();
                if (mode == 5) sel.SetResolveAll().SetByProduct();
                Try("features", [&] {
                    TSeqPos len = bh.GetBioseqLength();
                    CFeat_CI f = mode == 6 ? CFeat_CI(bh, CRange<TSeqPos>(len / 3, len / 2), eNa_strand_minus, sel.SetResolveAll()) : CFeat_CI(bh, sel);
                    cout << "mode " << mode << ": " << f.GetSize() << "\n";
                    for (; f; ++f) {
                        string s = Asn(f->GetMappedFeature());
                        cout << f->GetRange().GetFrom() << ".." << f->GetRange().GetTo() << " " << s;
                        if (mode == 1) Try("label", [&] {
                            string label;
                            feature::GetLabel(f->GetOriginalFeature(), &label, feature::fFGL_Content, &scope);
                            cout << "label " << label << "\n";
                        });
                        if (mode == 1) feats.push_back(*f);
                    }
                });
            }
            // everything on the parts, in the order of the search
            if (bh.IsSetInst_Ext() && (bh.GetInst_Ext().IsSeg() || bh.GetInst_Ext().IsDelta())) {
                CSeq_loc all;
                all.SetMix();
                if (bh.GetInst_Ext().IsSeg()) {
                    all.SetMix().Set() = bh.GetInst_Ext().GetSeg().Get();
                } else {
                    for (auto& d : bh.GetInst_Ext().GetDelta().Get()) if (d->IsLoc()) all.SetMix().Set().push_back(Ref(const_cast<CSeq_loc*>(&d->GetLoc())));
                }
                for (int mode = 0; mode < 3; ++mode) Try("parts", [&] {
                    SAnnotSelector sel;
                    sel.SetAnnotType(CSeq_annot::C_Data::e_Ftable);
                    if (mode == 1) sel.SetResolveAll();
                    if (mode == 2) sel.SetResolveAll().SetOverlapTotalRange();
                    CFeat_CI f(scope, all, sel);
                    cout << "parts " << mode << ": " << f.GetSize() << "\n";
                    for (; f; ++f) cout << Asn(f->GetMappedFeature());
                });
            }
            // a new one after an exception, which leaves a tree half made
            unique_ptr<feature::CFeatTree> tree(new feature::CFeatTree);
            for (auto& f : feats) {
                if (f.GetFeatSubtype() != CSeqFeatData::eSubtype_cdregion) continue;
                bool made = false;
                Try("gene", [&] {
                    tree->AddGenesForCds(f);
                    CMappedFeat g = feature::GetBestGeneForCds(f, tree.get());
                    made = true;
                    cout << "gene: ";
                    if (g) cout << Asn(g.GetMappedFeature()); else cout << "none\n";
                });
                if (!made) tree.reset(new feature::CFeatTree);
            }
            for (size_t a = 0; a < min(feats.size(), size_t(7)); ++a) {
                Try("search", [&] {
                    cout << "found:";
                    for (CFeat_CI f(scope, feats[a].GetLocation(), SAnnotSelector().SetAnnotType(CSeq_annot::C_Data::e_Ftable).SetResolveAll()); f; ++f)
                        cout << " " << int(f->GetFeatSubtype()) << ":" << f->GetRange().GetFrom() << ".." << f->GetRange().GetTo();
                    cout << "\n";
                });
                for (int t = sequence::eOverlap_Simple; t <= sequence::eOverlap_Interval; ++t)
                    Try("best", [&] {
                        CConstRef<CSeq_feat> g = sequence::GetBestOverlappingFeat(feats[a].GetLocation(), CSeqFeatData::e_Gene, sequence::EOverlapType(t), scope);
                        cout << "best " << t << ": ";
                        if (g) cout << Asn(*g); else cout << "none\n";
                    });
                for (size_t b = 0; b < min(feats.size(), size_t(7)); ++b) {
                    cout << a << "/" << b;
                    for (int t = sequence::eOverlap_Simple; t <= sequence::eOverlap_Interval; ++t) {
                        try {
                            cout << " " << sequence::TestForOverlap64(feats[a].GetLocation(), feats[b].GetLocation(), sequence::EOverlapType(t), kInvalidSeqPos, &scope);
                        } catch (CException&) {
                            cout << " x";
                        }
                    }
                    try {
                        cout << " c" << int(sequence::Compare(feats[a].GetLocation(), feats[b].GetLocation(), &scope, sequence::fCompareOverlapping));
                    } catch (CException&) {
                        cout << " x";
                    }
                    cout << "\n";
                }
            }
        }
    }
    return 0;
}
