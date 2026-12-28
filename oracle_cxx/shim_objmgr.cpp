// objmgr: sequences, maps and vectors in a scope; objmgr/util/seq_loc_util; util/random_gen.
#include <ncbi_pch.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objects/general/general__.hpp>
#include <objects/seq/seq__.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objmgr/seq_vector.hpp>
#include <objmgr/seqdesc_ci.hpp>
#include <objmgr/util/sequence.hpp>
#include <serial/serial.hpp>
#include <serial/objistr.hpp>
#include <util/random_gen.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

static thread_local string s_Result;
static void s_Int(Int8 v) { s_Result += NStr::Int8ToString(v) + ' '; }
static void s_Error(const CException& e) { s_Result += string("throw ") + e.GetType() + " " + e.GetMsg() + "\n"; }
static void s_Hex(const string& s)
{
    char b[3];
    for (unsigned char c : s) { snprintf(b, 3, "%02x", c); s_Result += b; }
    s_Result += '\n';
}
#define TRY(x) try { x; } catch (const CException& e) { s_Error(e); }

template<class T> static void s_Read(T& x, const char* asn, size_t len)
{
    unique_ptr<CObjectIStream> in(CObjectIStream::CreateFromBuffer(eSerial_AsnText, asn, len));
    *in >> x;
}

// spec: "coding strand add_mode"; then one operation per line.
extern "C" const char* cxx_objmgr(const char* spec, const char* set_asn, size_t set_len, const char* loc_asn, size_t loc_len, size_t* n)
{
    s_Result.erase();
    try {
        istringstream in(spec);
        int coding, strand, mode;
        in >> coding >> strand >> mode;
        CRef<CBioseq_set> bss(new CBioseq_set);
        s_Read(*bss, set_asn, set_len);
        CSeq_loc loc;
        s_Read(loc, loc_asn, loc_len);
        CRef<CScope> scope(new CScope(*CObjectManager::GetInstance()));
        if (mode == 0) {
            CRef<CSeq_entry> e(new CSeq_entry);
            e->SetSet(*bss);
            scope->AddTopLevelSeqEntry(*e);
        } else {
            NON_CONST_ITERATE(CBioseq_set::TSeq_set, it, bss->SetSeq_set()) {
                if ((*it)->IsSeq()) scope->AddBioseq((*it)->SetSeq());
                else scope->AddTopLevelSeqEntry(**it);
            }
        }
        TRY(s_Int(sequence::GetLength(loc, scope)))
        TRY(s_Result += sequence::GetId(loc, scope).AsFastaString() + " ")
        TRY(s_Int(sequence::GetStrand(loc, scope)))
        TRY(s_Int(sequence::GetStart(loc, scope, eExtreme_Positional)))
        TRY(s_Int(sequence::GetStop(loc, scope, eExtreme_Positional)))
        if (const CSeq_id* id = loc.GetId()) {
            CBioseq_Handle bh = scope->GetBioseqHandle(*id);
            if (!bh) s_Result += "unknown ";
            else {
                s_Result += bh.GetBioseqCore()->GetFirstId()->AsFastaString() + " ";
                TRY(s_Int(bh.GetBioseqLength()))
                { string id = bh.GetAccessSeq_id_Handle().AsString(); s_Result += id.substr(id.find('|')) + " "; }
                for (CSeqdesc_CI it(bh, CSeqdesc::e_Title); it; ++it) s_Result += it->GetTitle() + "|";
                for (CSeqdesc_CI it(bh); it; ++it) s_Int(it->Which());
                for (CSeqdesc_CI it(bh, CSeqdesc::e_Title, 1); it; ++it) s_Result += it->GetTitle() + "|";
            }
        }
        s_Result += "\n";
        CSeqVector v(loc, *scope, CBioseq_Handle::EVectorCoding(coding), ENa_strand(strand));
        s_Int(v.size()); s_Int(v.IsProtein()); s_Int(v.IsNucleotide()); s_Int(v.GetCoding());
        s_Result += "\n";
        int op; long a, b, c;
        while (in >> op >> a >> b >> c) {
            try {
                switch (op) {
                case 0: s_Int(v[a]); break;
                case 1: { string s; v.GetSeqData(a, b, s); s_Hex(s); break; }
                case 2: s_Int(v.IsInGap(a)); s_Int(v.GetGapSizeForward(a)); break;
                case 3: {
                    CSeqVector_CI it(v, ENa_strand(c), a);
                    string s;
                    for (int i = 0; it && i < b; i++, ++it) { s += char(*it); s += char(it.IsInGap()); }
                    s_Int(it.GetPos());
                    for (int i = 0; it.GetPos() > 0 && i < b / 2 + 1; i++) { --it; s += char(*it); }
                    s_Hex(s);
                    s_Int(it.HasZeroGapBefore()); s_Int(it.GetGapSizeBackward());
                    break;
                }
                case 4: v.SetCoding(CSeq_data::E_Choice(a)); break;
                case 5: v.SetStrand(ENa_strand(a)); break;
                case 6: s_Int(v.CanGetRange(a, b)); break;
                }
            } catch (const CException& e) { s_Error(e); }
        }
    } catch (const CException& e) { s_Error(e); }
    *n = s_Result.size();
    return s_Result.data();
}

extern "C" const char* cxx_random(unsigned seed, unsigned range, size_t* n)
{
    s_Result.erase();
    CRandom a(seed), b;
    for (int i = 0; i < 40; i++) {
        s_Int(a.GetRand()); s_Int(a.GetRand(3, 3 + range)); s_Int(a.GetRandIndex(range + 1)); s_Int(b.GetRand());
        s_Result += NStr::UInt8ToString(a.GetRandIndexUint8((Uint8(range) << 20) + seed + 1)) + " ";
    }
    *n = s_Result.size();
    return s_Result.data();
}
