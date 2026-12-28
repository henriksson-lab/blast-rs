// util/sequtil, objects/seq/seqport_util, objects/seqfeat/Genetic_code_table
#include <ncbi_pch.hpp>
#include <objects/seq/Seq_data.hpp>
#include <objects/seq/IUPACaa.hpp>
#include <objects/seq/IUPACna.hpp>
#include <objects/seq/NCBI2na.hpp>
#include <objects/seq/NCBI4na.hpp>
#include <objects/seq/NCBI8aa.hpp>
#include <objects/seq/NCBI8na.hpp>
#include <objects/seq/NCBIeaa.hpp>
#include <objects/seq/NCBIstdaa.hpp>
#include <objects/seq/seqport_util.hpp>
#include <objects/seqfeat/Genetic_code.hpp>
#include <objects/seqfeat/Genetic_code_table.hpp>
#include <util/sequtil/sequtil_convert.hpp>
#include <util/sequtil/sequtil_expt.hpp>
#include <util/sequtil/sequtil_manip.hpp>
#include <list>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

static thread_local string s_Result;
static const char* s_Return(size_t* n)
{
    *n = s_Result.size();
    return s_Result.data();
}

// Remembers the segments. Overheads like those of CDelta_ext::AddAndSplit.
class CTarget : public CSeqConvert::IPackTarget
{
public:
    CTarget(size_t overhead, bool gaps) : m_Overhead(overhead), m_Gaps(gaps) {}
    SIZE_TYPE GetOverhead(TCoding coding) const override { return coding == CSeqUtil::e_not_set ? m_Overhead / 2 : m_Overhead; }
    bool GapsOK(TCodingType) const override { return m_Gaps; }
    char* NewSegment(TCoding coding, TSeqPos length) override
    {
        size_t n = coding == CSeqUtil::e_not_set ? 0 : coding == CSeqUtil::e_Ncbi2na ? (length + 3) / 4
            : coding == CSeqUtil::e_Ncbi4na ? (length + 1) / 2 : length;
        m_Segments.push_back(string(n, 0));
        m_Head.push_back(NStr::IntToString(int(coding)) + ' ' + NStr::UIntToString(length) + ' ');
        return const_cast<char*>(m_Segments.back().data());
    }
    size_t m_Overhead;
    bool m_Gaps;
    list<string> m_Segments, m_Head;
};

// op 0: Convert, 1: ReverseComplement, 2: the same in place, 3: Pack, 4: Pack with a target (pos: overhead, to: gaps)
extern "C" const char* cxx_sequtil(int op, const char* s, size_t len, int from, int to, unsigned pos, unsigned length, size_t* n)
{
    string src(s, len), dst;
    CSeqUtil::TCoding f = CSeqUtil::TCoding(from), t = CSeqUtil::TCoding(to);
    size_t r = 0;
    try {
        switch (op) {
        case 0: r = CSeqConvert::Convert(src, f, pos, length, dst, t); break;
        case 1: r = CSeqManip::ReverseComplement(src, f, pos, length, dst); break;
        case 2: r = CSeqManip::ReverseComplement(src, f, pos, length); dst = src; break;
        case 3: {
            vector<char> v;
            r = CSeqConvert::Pack(src, f, v, t, length);
            dst = string(v.data(), v.size()) + char(t);
            break;
        }
        case 4: {
            CTarget target(pos, to);
            r = CSeqConvert::Pack(src, f, target, length);
            auto h = target.m_Head.begin();
            for (auto& x : target.m_Segments) dst += *h++ + x + '\n';
            break;
        }
        }
    } catch (CException& e) {
        dst = "exception " + e.GetMsg();
    }
    s_Result = NStr::SizetToString(r) + ' ' + dst;
    return s_Return(n);
}

static CSeq_data* s_Data(const char* s, size_t len, int code)
{
    return new CSeq_data(string(s, len), CSeq_data::E_Choice(code));
}

static string s_Text(const CSeq_data& d)
{
    vector<char> v;
    string s;
    switch (d.Which()) {
    case CSeq_data::e_Iupacna: s = d.GetIupacna().Get(); break;
    case CSeq_data::e_Iupacaa: s = d.GetIupacaa().Get(); break;
    case CSeq_data::e_Ncbieaa: s = d.GetNcbieaa().Get(); break;
    case CSeq_data::e_Ncbi2na: v = d.GetNcbi2na().Get(); break;
    case CSeq_data::e_Ncbi4na: v = d.GetNcbi4na().Get(); break;
    case CSeq_data::e_Ncbi8na: v = d.GetNcbi8na().Get(); break;
    case CSeq_data::e_Ncbi8aa: v = d.GetNcbi8aa().Get(); break;
    case CSeq_data::e_Ncbistdaa: v = d.GetNcbistdaa().Get(); break;
    default: break;
    }
    return NStr::IntToString(int(d.Which())) + ' ' + s + string(v.data(), v.size());
}

// op 0: Convert to code `to`, 1: Pack to `length`, 2: FastValidate, 3: Validate
extern "C" const char* cxx_seqport(int op, const char* s, size_t len, int from, int to, unsigned pos, unsigned length, size_t* n)
{
    try {
        CRef<CSeq_data> d(s_Data(s, len, from));
        if (op == 0) {
            CSeq_data out;
            TSeqPos r = CSeqportUtil::Convert(*d, &out, CSeq_data::E_Choice(to), pos, length);
            s_Result = NStr::UIntToString(r) + ' ' + s_Text(out);
        } else if (op == 1) {
            TSeqPos r = CSeqportUtil::Pack(d, length);
            s_Result = NStr::UIntToString(r) + ' ' + s_Text(*d);
        } else if (op == 2) {
            s_Result = CSeqportUtil::FastValidate(*d, pos, length) ? "valid" : "invalid";
        } else {
            vector<TSeqPos> bad;
            CSeqportUtil::Validate(*d, &bad, pos, length);
            s_Result = "";
            for (TSeqPos x : bad) s_Result += NStr::UIntToString(x) + ' ';
        }
    } catch (CException& e) {
        s_Result = "exception " + e.GetMsg();
    } catch (exception& e) {
        s_Result = string("exception ") + e.what();
    }
    return s_Return(n);
}

template<class F> static void s_Try(string& o, F f)
{
    try {
        o += f();
    } catch (exception& e) {
        o += e.what();
    }
    o += '\n';
}

// All code tables and genetic codes.
extern "C" const char* cxx_code_tables(size_t* n)
{
    string o;
    for (int a = 0; a <= 12; ++a) {
        CSeq_data::E_Choice from = CSeq_data::E_Choice(a);
        if (a <= 10) {
            s_Try(o, [&] { return NStr::IntToString(int(CSeqportUtil::IsCodeAvailable(from))); });
            s_Try(o, [&] {
                CSeqportUtil::TPair p = CSeqportUtil::GetCodeIndexFromTo(from);
                return NStr::UIntToString(p.first) + ' ' + NStr::UIntToString(p.second);
            });
            for (unsigned i = 0; i < 260; ++i) {
                s_Try(o, [&] { return NStr::UIntToString(CSeqportUtil::GetIndexComplement(from, i)); });
            }
            for (int b = 0; b <= 10; ++b) {
                for (unsigned i = 0; i < 260; ++i) {
                    s_Try(o, [&] { return NStr::UIntToString(CSeqportUtil::GetMapToIndex(from, CSeq_data::E_Choice(b), i)); });
                }
            }
        }
    }
    for (int id = -1; id < 40; ++id) {
        o += CGen_code_table::GetNcbieaa(id) + ' ' + CGen_code_table::GetSncbieaa(id) + '\n';
    }
    for (const auto& gc : CGen_code_table::GetCodeTable().Get()) {
        o += NStr::IntToString(gc->GetId()) + ' ' + gc->GetName() + '\n';
    }
    static const char kBases[] = "ACGTUNacgtu-";
    for (int i = 0; i < 12 * 12 * 12; ++i) {
        o += NStr::IntToString(CGen_code_table::CodonToIndex(kBases[i / 144], kBases[i / 12 % 12], kBases[i % 12])) + ' ';
    }
    s_Result = o;
    return s_Return(n);
}
