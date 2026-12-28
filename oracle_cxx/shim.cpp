// C entry points to functions of NCBI's C++ toolkit, for comparison with the Rust port.
#include <ncbi_pch.hpp>
#include <corelib/ncbistr.hpp>
#include <corelib/ncbithr.hpp>
#include <objects/seqloc/Seq_id.hpp>
#include <objects/general/Object_id.hpp>
#include <objects/seq/Bioseq.hpp>
#include <serial/objostrasnb.hpp>
#include <serial/serial.hpp>
#include <objtools/blast/seqdb_reader/seqdbcommon.hpp>
#include <objtools/blast/seqdb_reader/seqidlist_reader.hpp>
#include <objtools/blast/seqdb_reader/impl/seqdbisam.hpp>
#include <objtools/blast/seqdb_reader/impl/seqdbatlas.hpp>
#include <objtools/blast/seqdb_reader/seqdbexpert.hpp>
#include <objtools/blast/seqdb_reader/seqdbblob.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);

// Text results are returned in a buffer that lasts until the next call of the thread.
static thread_local string s_Result;
static const char* s_Return(const string& s, size_t* n)
{
    s_Result = s;
    *n = s_Result.size();
    return s_Result.data();
}

static string s_Hex(const CSerialObject& obj)
{
    ostringstream os;
    {
        CObjectOStreamAsnBinary out(os, eFNP_Replace);
        out.Write(&obj, obj.GetThisTypeInfo());
    }
    string hex;
    for (unsigned char c : os.str()) {
        hex += NStr::UIntToString(c, 0, 16) + ' ';
    }
    return hex;
}

// Everything the port of Seq_id.cpp can tell about an id, one item per line.
static void s_Describe(ostream& o, const CSeq_id& id)
{
    o << (int)id.Which() << '\n' << id.AsFastaString() << '\n';
    for (int type = 0; type < 5; ++type) {
        for (int flags : {0, 0x10, 0x20, 0x30, 0x40, 0x90}) {
            string label;
            id.GetLabel(&label, CSeq_id::ELabelType(type), flags);
            o << label << '\n';
        }
        string label;
        int ver = -7;
        id.GetLabel(&label, &ver, CSeq_id::ELabelType(type));
        o << label << ' ' << ver << '\n';
    }
    o << id.TextScore() << ' ' << id.BestRankScore() << ' ' << id.FastaAAScore() << ' ' << id.FastaNAScore() << ' '
      << id.BlastScore() << ' ' << id.StrictBlastScore() << ' ' << (unsigned)id.IdentifyAccession() << '\n';
    list<string> second;
    o << id.ComposeOSLT(&second, 3) << '\n';
    for (const string& s : second) {
        o << s << '\n';
    }
    if (id.Which() != CSeq_id::e_not_set) {
        o << s_Hex(id) << '\n';
    }
}

extern "C" {

size_t cxx_double_to_string_posix(double v, unsigned precision, char* buf, size_t size)
{
    return NStr::DoubleToStringPosix(v, precision, buf, size);
}

double cxx_string_to_double_posix(const char* s, size_t* used, int finite)
{
    char* end = 0;
    double r = NStr::StringToDoublePosix(s, &end, finite ? NStr::fDecimalPosixFinite : 0);
    *used = end - s;
    return r;
}

const char* cxx_seq_id(const char* s, size_t len, int flags, int many, size_t* n)
{
    ostringstream o;
    try {
        CTempString str(s, len);
        if (many) {
            CBioseq::TId ids;
            try {
                o << CSeq_id::ParseIDs(ids, str, flags) << '\n';
            } catch (CException& e) {
                o << "error " << e.GetMsg() << '\n';
            }
            for (auto& id : ids) {
                s_Describe(o, *id);
            }
        } else {
            CSeq_id id(str, flags);
            s_Describe(o, id);
        }
    } catch (CException& e) {
        o << "error " << e.GetMsg() << '\n';
    }
    return s_Return(o.str(), n);
}

unsigned cxx_identify_accession(const char* s, size_t len, int flags)
{
    return CSeq_id::IdentifyAccession(CTempString(s, len), flags);
}

// Compare() * 4 + sign of CompareOrdered() + 1, or -1 if an id isn't valid
int cxx_seq_id_compare(const char* a, size_t na, const char* b, size_t nb, int flags)
{
    try {
        CSeq_id x(CTempString(a, na), flags), y(CTempString(b, nb), flags);
        int c = x.CompareOrdered(y);
        return x.Compare(y) * 4 + (c > 0) - (c < 0) + 1;
    } catch (CException&) {
        return -1;
    }
}

int cxx_string_to_int(int which, const char* s, size_t len, int flags, int base, Int8* v)
{
    CTempString str(s, len);
    try {
        switch (which) {
        case 0: *v = NStr::StringToInt8(str, flags, base); break;
        case 1: *v = (Int8)NStr::StringToUInt8(str, flags, base); break;
        case 2: *v = NStr::StringToInt(str, flags, base); break;
        case 3: *v = NStr::StringToUInt(str, flags, base); break;
        case 4: *v = NStr::StringToNonNegativeInt(str); break;
        }
        return 0;
    } catch (CException& e) {
        s_Result = e.GetMsg();
        return 1;
    }
}

int cxx_matches_mask(const char* s, const char* mask, int nocase)
{
    return NStr::MatchesMask(s, mask, nocase ? NStr::eNocase : NStr::eCase);
}

const char* cxx_last_result(size_t* n)
{
    *n = s_Result.size();
    return s_Result.data();
}

const char* cxx_printable_string(const char* s, size_t len, int mode, size_t* n)
{
    return s_Return(NStr::PrintableString(CTempString(s, len), mode), n);
}

const char* cxx_simplify(const char* s, size_t len, size_t* n)
{
    ostringstream o;
    string acc(s, len);
    try {
        Int8 num = -5;
        string str;
        bool simpler = false;
        int t = SeqDB_SimplifyAccession(acc, num, str, simpler);
        o << t << ' ' << num << ' ' << str << ' ' << simpler << '\n' << SeqDB_SimplifyAccession(acc) << '\n';
    } catch (CException& e) {
        o << "error " << e.GetMsg() << '\n';
    }
    try {
        CSeq_id id(acc, 0x1a);
        Int8 num = -5;
        string str;
        bool simpler = false;
        o << IsStringId(id) << ' ' << GetBlastSeqIdString(id, true) << ' ' << GetBlastSeqIdString(id, false) << '\n';
        int t = SeqDB_SimplifySeqid(id, 0, num, str, simpler);
        o << t << ' ' << num << ' ' << str << ' ' << simpler << '\n';
    } catch (CException& e) {
        o << "error " << e.GetMsg() << '\n';
    }
    return s_Return(o.str(), n);
}

static void s_List(ostream& o, const CSeqDBGiList& l)
{
    for (int i = 0; i < l.GetNumGis(); ++i) o << l.GetGiOid(i).gi << '=' << l.GetGiOid(i).oid << ' ';
    for (int i = 0; i < l.GetNumTis(); ++i) o << l.GetTiOid(i).ti << '=' << l.GetTiOid(i).oid << ' ';
    for (int i = 0; i < l.GetNumSis(); ++i) o << l.GetSiOid(i).si << '=' << l.GetSiOid(i).oid << ' ';
    for (int i = 0; i < l.GetNumPigs(); ++i) o << l.GetPigOid(i).pig << '=' << l.GetPigOid(i).oid << ' ';
}

// Reads a list file of the given type; then the same after sorting; then whether it's binary.
const char* cxx_read_list(const char* fname, int type, size_t* n)
{
    ostringstream o;
    try {
        CSeqDBFileGiList l(fname, CSeqDBFileGiList::EIdType(type));
        s_List(o, l);
        for (TTaxId t : l.GetTaxIdsList()) o << t << ' ';
        l.InsureOrder(CSeqDBGiList::eGi);
        o << '\n';
        s_List(o, l);
        o << '\n' << l.GetListInfo().title << l.GetListInfo().db_vol_names << l.GetListInfo().num_ids << '\n';
        l.PreprocessIdsForISAMSiLookup();
        s_List(o, l);
    } catch (CException& e) {
        o << "error " << e.GetMsg();
    }
    o << '\n';
    try {
        o << SeqDB_IsBinaryGiList(fname) << SeqDB_IsBinaryTiList(fname) << '\n';
    } catch (CException& e) {
        o << "error " << e.GetMsg() << '\n';
    }
    return s_Return(o.str(), n);
}

void* cxx_isam_new(const char* db, char mol, char ext, int type)
{
    static CSeqDBAtlasHolder* holder = new CSeqDBAtlasHolder(NULL, true);
    try {
        return new CSeqDBIsam(holder->Get(), db, mol, ext, ESeqDBIdType(type));
    } catch (CException& e) {
        cerr << e.GetMsg() << endl;
        return 0;
    }
}

const char* cxx_isam_bounds(void* isam, int numeric, size_t* n)
{
    ostringstream o;
    int count = -1;
    if (numeric) {
        Int8 a = -1, b = -1;
        ((CSeqDBIsam*)isam)->GetIdBounds(a, b, count);
        o << a << ' ' << b << ' ' << count;
    } else {
        string a, b;
        ((CSeqDBIsam*)isam)->GetIdBounds(a, b, count);
        o << a << ' ' << b << ' ' << count;
    }
    return s_Return(o.str(), n);
}

const char* cxx_isam_string(void* isam, const char* s, size_t len, int adjusted, int version_check, size_t* n)
{
    ostringstream o;
    vector<int> oids;
    bool v = version_check;
    try {
        ((CSeqDBIsam*)isam)->StringToOids(string(s, len), oids, adjusted, v);
    } catch (CException& e) {
        o << "error " << e.GetMsg();
    }
    o << v;
    for (int oid : oids) o << ' ' << oid;
    return s_Return(o.str(), n);
}

const char* cxx_isam_hash(void* isam, unsigned hash, size_t* n)
{
    ostringstream o;
    vector<int> oids;
    ((CSeqDBIsam*)isam)->HashToOids(hash, oids);
    for (int oid : oids) o << oid << ' ';
    return s_Return(o.str(), n);
}

int cxx_isam_id(void* isam, Int8 id)
{
    int oid = -9;
    bool found = ((CSeqDBIsam*)isam)->IdToOid(id, oid);
    return found ? oid : -10 + oid;
}

// Translates a list: ids are numbers, or lines of text; negative lists give the status of each OID.
const char* cxx_isam_list(void* isam, const Int8* ids, size_t nids, const char* text, size_t len, int as_ti, int negative, int start, int end, size_t* n)
{
    ostringstream o;
    vector<string> lines;
    if (len) NStr::Split(CTempString(text, len), "\n", lines);
    try {
        if (negative) {
            CSeqDBNegativeList l;
            for (size_t i = 0; i < nids; ++i) if (as_ti) l.AddTi(ids[i]); else l.AddGi(ids[i]);
            for (auto& s : lines) l.AddSi(s);
            ((CSeqDBIsam*)isam)->IdsToOids(start, end, l);
            o << l.GetNumOids() << ' ';
            for (int i = 0; i < l.GetNumOids() + 3; ++i) o << l.GetOidStatus(i);
        } else {
            CSeqDBGiList l;
            for (size_t i = 0; i < nids; ++i) if (as_ti) l.AddTi(ids[i]); else l.AddGi(ids[i]);
            for (auto& s : lines) l.AddSi(s);
            ((CSeqDBIsam*)isam)->IdsToOids(start, end, l);
            s_List(o, l);
        }
    } catch (CException& e) {
        o << "error " << e.GetMsg();
    }
    return s_Return(o.str(), n);
}


}  // extern "C"

// Runs a step and tells of the exception that it throws.
template<class F> static void s_Try(ostream& o, const char* what, F f)
{
    o << what << ": ";
    try {
        f();
    } catch (CException& e) {
        o << "error " << e.GetMsg();
    }
    o << '\n';
}

template<class T> static void s_Items(ostream& o, const T& v)
{
    for (const auto& i : v) o << i << ' ';
}

static void s_Bytes(ostream& o, const char* p, int n)
{
    static const char* d = "0123456789ABCDEF";
    for (int i = 0; i < n; ++i) o << d[(p[i] >> 4) & 15] << d[p[i] & 15];
}

static void s_Ranges(ostream& o, CSeqDB::TSequenceRanges& r)
{
    for (size_t i = 0; i < r.size(); ++i) o << r[i].first << '-' << r[i].second << ' ';
}

static void s_Oid(ostream& o, CSeqDBExpert& db, int oid, const vector<int>& algos)
{
    const bool nucl = db.GetSequenceType() == CSeqDB::eNucleotide;
    o << "oid " << oid << '\n';
    s_Try(o, "length", [&] { o << db.GetSeqLength(oid) << ' ' << db.GetSeqLengthApprox(oid); });
    CRef<CSeq_id> last;
    s_Try(o, "ids", [&] {
        for (auto& id : db.GetSeqIDs(oid)) { o << id->AsFastaString() << ' '; last = id; }
    });
    s_Try(o, "gi", [&] { o << db.GetSeqGI(oid); });
    s_Try(o, "gis", [&] { vector<TGi> v; db.GetGis(oid, v); s_Items(o, v); });
    s_Try(o, "oid to gi", [&] { TGi gi = -3; o << db.OidToGi(oid, gi) << ' ' << gi; });
    s_Try(o, "pig", [&] { int pig = -3; o << db.OidToPig(oid, pig) << ' ' << pig; });
    s_Try(o, "tax ids", [&] { vector<TTaxId> v; db.GetTaxIDs(oid, v); s_Items(o, v); });
    s_Try(o, "tax ids by gi", [&] { map<TGi, TTaxId> v; db.GetTaxIDs(oid, v); for (auto& i : v) o << i.first << '=' << i.second << ' '; });
    s_Try(o, "leaf tax ids", [&] { vector<TTaxId> v; db.GetLeafTaxIDs(oid, v); s_Items(o, v); });
    s_Try(o, "leaf tax ids by gi", [&] { map<TGi, set<TTaxId> > v; db.GetLeafTaxIDs(oid, v); for (auto& i : v) { o << i.first << '='; s_Items(o, i.second); } });
    s_Try(o, "all tax ids", [&] { set<TTaxId> v; db.GetAllTaxIDs(oid, v); s_Items(o, v); });
    s_Try(o, "header", [&] { CRef<CBlast_def_line_set> h = db.GetHdr(oid); if (h.NotEmpty()) o << s_Hex(*h); });
    s_Try(o, "bioseq", [&] { CRef<CBioseq> h = db.GetBioseq(oid); if (h.NotEmpty()) o << s_Hex(*h); });
    if (last.NotEmpty()) {
        s_Try(o, "bioseq for id", [&] { CRef<CBioseq> h = db.GetBioseqNoData(oid, ZERO_GI, last); if (h.NotEmpty()) o << s_Hex(*h); });
        if (last->IsGi()) s_Try(o, "bioseq for gi", [&] { CRef<CBioseq> h = db.GetBioseqNoData(oid, last->GetGi()); if (h.NotEmpty()) o << s_Hex(*h); });
    }
    s_Try(o, "sequence", [&] { const char* p = 0; int n = db.GetSequence(oid, &p); o << n << ' '; s_Bytes(o, p, nucl ? (n + 3) / 4 : n); db.RetSequence(&p); });
    s_Try(o, "raw", [&] { const char* p = 0; int n = 0, a = 0; db.GetRawSeqAndAmbig(oid, &p, &n, &a); o << n << ' ' << a << ' '; s_Bytes(o, p, n + a); db.RetSequence(&p); });
    for (int code : {kSeqDBNuclNcbiNA8, kSeqDBNuclBlastNA8}) {
        s_Try(o, "residues", [&] { const char* p = 0; int n = db.GetAmbigSeq(oid, &p, code); o << n << ' '; s_Bytes(o, p, n); db.RetAmbigSeq(&p); });
        s_Try(o, "part", [&] { const char* p = 0; int n = db.GetAmbigSeq(oid, &p, code, 3, 5 + oid % 40); o << n << ' '; s_Bytes(o, p, n); db.RetAmbigSeq(&p); });
    }
    s_Try(o, "data", [&] { CRef<CSeq_data> d = db.GetSeqData(oid, 2, 5); o << s_Hex(*d); });
    for (int algo : algos) {
        CSeqDB::TSequenceRanges r;
        s_Try(o, "mask", [&] { db.GetMaskData(oid, algo, r); s_Ranges(o, r); });
        s_Try(o, "masked", [&] { char* p = 0; int n = db.GetAmbigSeqAlloc(oid, &p, kSeqDBNuclBlastNA8, eMalloc, &r); o << n << ' ' << r.size() << ' '; s_Bytes(o, p, n); free(p); });
        s_Try(o, "partial", [&] {
            CSeqDB::TSequenceRanges parts, masks;
            db.GetMaskData(oid, algo, masks);
            int len = db.GetSeqLength(oid);
            CSeqDB::TOffsetPair r;
            r.second = min(len, 4);
            parts.push_back(r);
            r.first = 17;
            r.second = 40;
            if (len > 40) parts.push_back(r);
            char* p = 0;
            int n = db.GetAmbigPartialSeq(oid, &p, kSeqDBNuclBlastNA8, eMalloc, &parts, &masks);
            o << n << ' ' << masks.size() << ' ';
            s_Ranges(o, parts);
            if (p) { s_Bytes(o, p, min(len, 4)); if (len > 40) s_Bytes(o, p + 17, 23); }
            free(p);
        });
    }
    unsigned hash = 0;
    s_Try(o, "hash", [&] { hash = db.GetSequenceHash(oid); o << hash; });
    s_Try(o, "hash to oids", [&] { vector<int> v; db.HashToOids(hash, v); s_Items(o, v); });
}

extern "C" {

// Everything that the port of CSeqDB can tell about a database, opened with these lists.
// list_kind: 0 none, 1 positive, 2 negative. what: 1 each sequence, 2 look up ids, 4 buffers of threads (whose size
// depends on the largest file that any open database has).
const char* cxx_seqdb(const char* name, int seqtype, const char* list_file, int list_type, int list_kind, int begin, int end,
                      const char* ids, int what, size_t* n)
{
    ostringstream o;
    o << boolalpha;
    try {
        CRef<CSeqDBGiList> pos;
        CRef<CSeqDBNegativeList> neg;
        if (list_kind) pos.Reset(new CSeqDBFileGiList(list_file, CSeqDBFileGiList::EIdType(list_type)));
        if (list_kind == 2) {
            neg.Reset(new CSeqDBNegativeList);
            vector<TGi> gis;
            pos->GetGiList(gis);
            for (TGi i : gis) neg->AddGi(i);
            vector<TTi> tis;
            pos->GetTiList(tis);
            for (TTi i : tis) neg->AddTi(i);
            vector<string> sis;
            pos->GetSiList(sis);
            if (!sis.empty()) neg->SetSiList(sis);
            neg->SetListInfo(pos->GetListInfo());
            neg->AddTaxIds(pos->GetTaxIdsList());
            pos.Reset();
        }
        CRef<CSeqDB> base(new CSeqDB(name, CSeqDB::ESeqType(seqtype), begin, end, pos.GetPointerOrNull(), neg.GetPointerOrNull()));
        // The class only adds methods.
        CSeqDBExpert& db = static_cast<CSeqDBExpert&>(*base);
        s_Try(o, "title", [&] { o << db.GetTitle(); });
        s_Try(o, "date", [&] { o << db.GetDate(); });
        s_Try(o, "type", [&] { o << CSeqDB::ESeqType2String(db.GetSequenceType()) << ' ' << db.GetBlastDbVersion() << ' ' << db.GetDBNameList(); });
        s_Try(o, "counts", [&] { o << db.GetNumSeqs() << ' ' << db.GetNumSeqsStats() << ' ' << db.GetNumOIDs(); });
        s_Try(o, "lengths", [&] { o << db.GetTotalLength() << ' ' << db.GetTotalLengthStats() << ' ' << db.GetVolumeLength() << ' ' << db.GetMaxLength() << ' ' << db.GetMinLength(); });
        s_Try(o, "exact", [&] { o << db.GetExactTotalLength() << ' ' << db.GetNumSeqs() << ' ' << db.GetMaxLength() << ' ' << db.GetMinLength(); });
        for (bool approx : {false, true})
            for (auto t : {CSeqDB::eUnfilteredAll, CSeqDB::eFilteredAll, CSeqDB::eFilteredRange})
                s_Try(o, "totals", [&] { int c = 0; Uint8 l = 0; db.GetTotals(t, &c, &l, approx); o << c << ' ' << l; });
        for (bool recursive : {false, true}) {
            s_Try(o, "volumes", [&] { vector<string> v; db.FindVolumePaths(v, recursive); s_Items(o, v); });
            s_Try(o, "paths", [&] { vector<string> v, a; CSeqDB::FindVolumePaths(name, CSeqDB::ESeqType(seqtype), v, &a, recursive); s_Items(o, v); o << "| "; s_Items(o, a); });
        }
        s_Try(o, "alias files", [&] {
            CSeqDB::TAliasFileValues v;
            db.GetAliasFileValues(v);
            for (auto& f : v) for (auto& e : f.second) { o << f.first << " {"; for (auto& i : e) o << i.first << '=' << i.second << "; "; o << "} "; }
        });
        s_Try(o, "id set", [&] {
            CSeqDBIdSet s = db.GetIdSet();
            o << s.Blank() << ' ' << s.IsPositive() << ' ';
            if (!s.Blank() && s.IsPositive()) s_List(o, *s.GetPositiveList());
            if (!s.Blank() && !s.IsPositive()) { auto l = s.GetNegativeList(); for (int i = 0; i < l->GetNumGis(); ++i) o << l->GetGi(i) << ' '; for (int i = 0; i < l->GetNumTis(); ++i) o << l->GetTi(i) << ' '; for (int i = 0; i < l->GetNumSis(); ++i) o << l->GetSi(i) << ' '; }
        });
        s_Try(o, "columns", [&] {
            vector<string> titles;
            db.ListColumns(titles);
            titles.push_back("none");
            for (auto& t : titles) {
                int id = db.GetColumnId(t);
                o << t << ' ' << id << ' ';
                if (id < 0) continue;
                for (auto& i : db.GetColumnMetaData(id)) o << i.first << '=' << i.second << "; ";
                vector<string> v;
                db.FindVolumePaths(v);
                for (auto& vol : v) for (auto& i : db.GetColumnMetaData(id, vol)) o << i.first << '=' << i.second << "; ";
                for (int oid = 0; oid < db.GetNumOIDs(); oid += 97) { CBlastDbBlob b; db.GetColumnBlob(id, oid, b); CTempString s = b.Str(); s_Bytes(o, s.data(), s.size()); o << ' '; }
            }
        });
        vector<int> algos;
        s_Try(o, "algorithms", [&] { db.GetAvailableMaskAlgorithms(algos); s_Items(o, algos); o << db.GetAvailableMaskAlgorithmDescriptions(); });
        algos.push_back(12345);
        for (int a : algos) s_Try(o, "algorithm", [&] { string p, q, r; db.GetMaskAlgorithmDetails(a, p, q, r); o << p << '|' << q << '|' << r; });
        for (const char* a : {"one", "two", "three", "first", "none"}) s_Try(o, "algorithm id", [&] { o << db.GetMaskAlgorithmId(a); });
        s_Try(o, "gi bounds", [&] { TGi a, b; int c; db.GetGiBounds(&a, &b, &c); o << a << ' ' << b << ' ' << c; });
        s_Try(o, "pig bounds", [&] { int a, b, c; db.GetPigBounds(&a, &b, &c); o << a << ' ' << b << ' ' << c; });
        s_Try(o, "string bounds", [&] { string a, b; int c; db.GetStringBounds(&a, &b, &c); o << a << ' ' << b << ' ' << c; });
        s_Try(o, "database tax ids", [&] { set<TTaxId> v; db.GetDBTaxIds(v); s_Items(o, v); });
        for (set<TTaxId> t : {set<TTaxId>{9606}, set<TTaxId>{562, 2, 77777}, set<TTaxId>{77777}})
            s_Try(o, "tax ids to oids", [&] { vector<blastdb::TOid> v; db.TaxIdsToOids(t, v); s_Items(o, v); o << "| "; s_Items(o, t); });
        for (int first : {0, 50, 100000}) for (Uint8 at : {Uint8(0), Uint8(30000), Uint8(1) << 40})
            s_Try(o, "oid at offset", [&] { o << db.GetOidAtOffset(first, at); });
        vector<int> all;
        s_Try(o, "all oids", [&] { for (int oid = 0; db.CheckOrFindOID(oid); ++oid) all.push_back(oid); s_Items(o, all); });
        for (int size : {7, 1000}) s_Try(o, "chunks", [&] {
            int state = 0, b = 0, e = 0;
            vector<int> v;
            for (int k = 0; k < 1000; ++k) {
                auto t = db.GetNextOIDChunk(b, e, size, v, &state);
                o << (t == CSeqDB::eOidList) << ' ' << b << ' ' << e << ' ' << state << ' ';
                if (t == CSeqDB::eOidList) { s_Items(o, v); if (v.empty()) break; } else if (b >= e) break;
            }
        });
        if (what & 1) {
            for (int oid : all) s_Oid(o, db, oid, algos);
            for (int oid : {-1, db.GetNumOIDs()}) s_Try(o, "outside", [&] { o << db.GetSeqLength(oid); });
        }
        if (what & 4) {
            db.SetNumberOfThreads(3);
            s_Try(o, "sequences in slices", [&] {
                size_t sum = 0;
                for (int oid : all) { const char* p; int n = db.GetSequence(oid, &p); sum = sum * 31 + n + p[0]; db.RetSequence(&p); }
                o << sum << ' ';
                int b = 0, e = 0;
                vector<int> v;
                for (int k = 0; k < 100; ++k) {
                    auto t = db.GetNextOIDChunk(b, e, 5, v);
                    o << (t == CSeqDB::eOidList) << ' ' << b << ' ' << e << ' ' << v.size() << ' ';
                    if (b >= e) break;
                }
            });
            db.SetNumberOfThreads(1);
        }
        if (what & 2) {
            vector<string> names;
            NStr::Split(ids, "\n", names);
            for (auto& id : names) {
                o << "id " << id << '\n';
                s_Try(o, "accession", [&] { vector<int> v; db.AccessionToOids(id, v); s_Items(o, v); });
                s_Try(o, "tax ids of", [&] { vector<TTaxId> v; db.GetTaxIdsForAccession(id, v); s_Items(o, v); });
                s_Try(o, "seq id", [&] {
                    CSeq_id si(id, CSeq_id::fParse_RawText | CSeq_id::fParse_AnyLocal | CSeq_id::fParse_PartialOK);
                    vector<int> v;
                    db.SeqidToOids(si, v);
                    s_Items(o, v);
                    int oid = -9;
                    o << db.SeqidToOid(si, oid) << ' ' << oid << ' ';
                    if (si.IsGi()) { oid = -9; int pig = -9; o << db.GiToOid(si.GetGi(), oid) << ' ' << oid << ' '; o << db.GiToPig(si.GetGi(), pig) << ' ' << pig; }
                });
            }
            s_Try(o, "accessions", [&] { vector<blastdb::TOid> v; db.AccessionsToOids(names, v); s_Items(o, v); });
        }
    } catch (CSeqDBException& e) {
        // Only the class itself tells the code.
        o << "error " << e.GetType() << ' ' << e.GetErrCode() << ' ' << e.GetMsg() << '\n';
    } catch (CException& e) {
        o << "error " << e.GetType() << ' ' << e.GetErrCode() << ' ' << e.GetMsg() << '\n';
    }
    return s_Return(o.str(), n);
}

// The first thread that asks is the toolkit's main thread.
unsigned cxx_get_self()
{
    return CThread::GetSelf();
}

}
