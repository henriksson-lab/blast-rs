// algo/blast/blastinput: sequences from FASTA; algo/blast/api: a PSSM from a multiple alignment.
#include <ncbi_pch.hpp>
#include <corelib/ncbidiag.hpp>
#include <objects/seqset/Bioseq_set.hpp>
#include <objects/seqset/Seq_entry.hpp>
#include <objects/seqloc/Seq_loc.hpp>
#include <objects/scoremat/PssmWithParameters.hpp>
#include <objmgr/object_manager.hpp>
#include <objmgr/scope.hpp>
#include <objtools/readers/reader_exception.hpp>
#include <objtools/readers/aln_reader.hpp>
#include <serial/serial.hpp>
#include <serial/objostr.hpp>
#include <algo/blast/api/msa_pssm_input.hpp>
#include <algo/blast/api/pssm_engine.hpp>
#include <algo/blast/api/blast_aux.hpp>
#include <algo/blast/blastinput/blast_input.hpp>
#include <algo/blast/blastinput/blast_fasta_input.hpp>
#include <sstream>
USING_NCBI_SCOPE;
USING_SCOPE(objects);
USING_SCOPE(blast);

static thread_local string s_Result;
static thread_local string s_Messages;

struct CCollect : public CDiagHandler {
    void Post(const SDiagMessage& m) override { s_Messages += "message " + NStr::IntToString(m.m_Severity) + " " + string(m.m_Buffer, m.m_BufferLen) + "\n"; }
};

static void s_Collect()
{
    static bool done = (SetDiagHandler(new CCollect), SetDiagPostLevel(eDiag_Warning), true);
    (void)done;
    s_Result.erase();
    s_Messages.erase();
}

static void s_Asn(ostream& os, const CSerialObject& x)
{
    unique_ptr<CObjectOStream> out(CObjectOStream::Open(eSerial_AsnText, os));
    out->SetVerifyData(eSerialVerifyData_No);
    out->FixNonPrint(eFNP_Allow);
    *out << x;
}

static const char* s_Finish(ostringstream& os, size_t* n)
{
    s_Result = os.str() + s_Messages;
    *n = s_Result.size();
    return s_Result.data();
}

// spec: protein strand lowercase believe from to retrieve counter threshold skip_check gaps_to_ns subject from_string how batch_size
extern "C" const char* cxx_fasta(const char* spec, const char* data, size_t len, size_t* n)
{
    s_Collect();
    ostringstream os;
    istringstream is(spec);
    int protein, strand, lowercase, believe, from, to, retrieve, counter, skip, to_ns, subject, from_string, how, batch;
    unsigned threshold;
    is >> protein >> strand >> lowercase >> believe >> from >> to >> retrieve >> counter >> threshold >> skip >> to_ns >> subject >> from_string >> how >> batch;
    try {
        SDataLoaderConfig dl(protein != 0, SDataLoaderConfig::eUseNoDataLoaders);
        TSeqRange range;
        if (from >= 0) range.SetFrom(from);
        if (to >= 0) range.SetTo(to);
        CBlastInputSourceConfig config(dl, ENa_strand(strand), lowercase, believe, range, retrieve, counter, threshold, skip);
        config.SetConvertGapsToNs(to_ns);
        if (subject) config.SetSubjectLocalIdMode(); else config.SetQueryLocalIdMode();
        CRef<CObjectManager> om = CObjectManager::GetInstance();
        CScope scope(*om);
        string text(data, len); // the source keeps a pointer to it
        istringstream in(text);
        CRef<CBlastFastaInputSource> source(from_string ? new CBlastFastaInputSource(text, config) : new CBlastFastaInputSource(in, config));
        CBlastInput input(source, batch ? batch : kMax_Int);
        auto print = [&](const CSeq_loc& loc, CScope& s) {
            s_Asn(os, loc);
            CBioseq_Handle bh = s.GetBioseqHandle(*loc.GetId());
            if (bh) s_Asn(os, *bh.GetCompleteBioseq()); else os << "no bioseq\n";
        };
        do {
            os << "batch\n";
            if (how & 1) {
                TSeqLocVector v = how & 2 ? input.GetNextSeqLocBatch(scope) : input.GetAllSeqLocs(scope);
                ITERATE (TSeqLocVector, i, v) {
                    print(*i->seqloc, *i->scope);
                    os << i->genetic_code_id << "\n";
                    if (i->mask) s_Asn(os, *i->mask); else os << "no mask\n";
                }
            } else {
                CRef<CBlastQueryVector> v = how & 2 ? input.GetNextSeqBatch(scope) : input.GetAllSeqs(scope);
                for (size_t i = 0; i < v->Size(); i++) {
                    CRef<CBlastSearchQuery> q = v->GetBlastSearchQuery(i);
                    print(*q->GetQuerySeqLoc(), *q->GetScope());
                    os << q->GetGeneticCodeId() << "\n";
                    TMaskedQueryRegions m = q->GetMaskedRegions();
                    ITERATE (TMaskedQueryRegions, j, m) { s_Asn(os, (*j)->GetInterval()); os << (*j)->GetFrame() << "\n"; }
                }
            }
            os << input.GetNumSeqsProcessed() << " " << input.GetTotalLengthProcessed() << "\n";
        } while ((how & 2) && !input.End());
    }
    catch (const CObjReaderParseException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << " " << e.GetPos() << "\n"; }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    catch (const exception& e) { os << "throw std " << e.what() << "\n"; }
    return s_Finish(os, n);
}

// spec: master_index nsg_compatibility save_ascii gap_open gap_extend matrix
extern "C" const char* cxx_msa(const char* spec, const char* data, size_t len, size_t* n)
{
    s_Collect();
    ostringstream os;
    istringstream is(spec);
    int master, nsg, ascii, open, extend;
    string matrix;
    string reader_only;
    is >> master >> nsg >> ascii >> open >> extend >> matrix >> reader_only;
    // why a file can't be read: CPsiBlastInputClustalW doesn't tell
    try {
        istringstream in(string(data, len));
        CAlnReader reader(in);
        reader.SetClustal(CAlnReader::eAlpha_Protein);
        reader.Read(false, true);
        ITERATE (vector<string>, s, reader.GetSeqs()) os << *s << "\n";
        s_Asn(os, *reader.GetSeqEntry());
    }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    catch (const exception& e) { os << "throw std " << e.what() << "\n"; }
    if (!reader_only.empty()) return s_Finish(os, n);
    try {
        istringstream in(string(data, len));
        CPSIBlastOptions opts;
        PSIBlastOptionsNew(&opts);
        opts->nsg_compatibility_mode = nsg;
        CPSIDiagnosticsRequest diags(PSIDiagnosticsRequestNewEx(ascii));
        CPsiBlastInputClustalW input(in, *opts, matrix.c_str(), diags, NULL, 0, open, extend, master);
        CPssmEngine engine(&input);
        s_Asn(os, *engine.Run());
    }
    catch (const CException& e) { os << "throw " << e.GetType() << " " << e.GetErrCodeString() << " " << e.GetMsg() << "\n"; }
    catch (const exception& e) { os << "throw std " << e.what() << "\n"; }
    return s_Finish(os, n);
}
