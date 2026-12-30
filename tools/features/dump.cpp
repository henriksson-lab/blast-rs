// Prints titles, features found on each sequence, overlaps and best genes for Seq-entries in text ASN.1.
// The Rust version is examples/feature_dump.rs; tools/features/cmp.py compares them.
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
USING_NCBI_SCOPE;
USING_SCOPE(objects);

template <class F> void Try(const char* what, F f) {
    try {
        f();
    } catch (CException& e) {
        cout << what << " failed: " << e.GetMsg() << "\n";
    }
}

int main(int argc, const char** argv) {
    SetDiagPostLevel(eDiag_Fatal);
    CRef<CObjectManager> om = CObjectManager::GetInstance();
    CScope scope(*om);
    vector<CSeq_entry_Handle> entries;
    for (int i = 1; i < argc; ++i) {
        CNcbiIfstream in(argv[i]);
        CRef<CSeq_entry> e(new CSeq_entry);
        in >> MSerial_AsnText >> *e;
        entries.push_back(scope.AddTopLevelSeqEntry(*e));
    }
    sequence::CDeflineGenerator shared;
    for (auto& seh : entries) {
        for (CBioseq_CI it(seh); it; ++it) {
            CBioseq_Handle bh = *it;
            cout << "== " << bh.GetSeqId()->AsFastaString() << "\n";
            for (int flags : {0, 1, 3, 4, 8, 16, 256}) {
                Try("title", [&] { cout << flags << " " << sequence::CDeflineGenerator().GenerateDefline(bh, flags) << "\n"; });
            }
            Try("old title", [&] { cout << "old " << sequence::GetTitle(bh) << "\n"; });
            Try("title", [&] { cout << "shared " << shared.GenerateDefline(bh, 1) << "\n"; });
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
                        cout << f->GetRange().GetFrom() << ".." << f->GetRange().GetTo() << " " << MSerial_AsnText << f->GetMappedFeature();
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
                    for (; f; ++f) cout << MSerial_AsnText << f->GetMappedFeature();
                });
            }
            feature::CFeatTree tree;
            for (auto& f : feats) {
                if (f.GetFeatSubtype() != CSeqFeatData::eSubtype_cdregion) continue;
                Try("gene", [&] {
                    tree.AddGenesForCds(f);
                    CMappedFeat g = feature::GetBestGeneForCds(f, &tree);
                    cout << "gene: ";
                    if (g) cout << MSerial_AsnText << g.GetMappedFeature(); else cout << "none\n";
                });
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
                        if (g) cout << MSerial_AsnText << *g; else cout << "none\n";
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
