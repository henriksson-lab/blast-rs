// algo/blast/api: options and their handles. A script of commands gives a text of results.
#include <ncbi_pch.hpp>
#include <objects/blast/blast__.hpp>
#include <objects/blast/names.hpp>
#include <serial/serial.hpp>
#include <serial/objostr.hpp>
#include <algo/blast/core/blast_options.h>
#include <algo/blast/core/gencode_singleton.h>
#include <sstream>
#include <map>
#define private public
#define protected public
#include <algo/blast/api/blast_options.hpp>
#include <algo/blast/api/blast_options_handle.hpp>
#include <algo/blast/api/blast_nucl_options.hpp>
#include <algo/blast/api/blast_advprot_options.hpp>
#include <algo/blast/api/disc_nucl_options.hpp>
#include <algo/blast/api/magicblast_options.hpp>
#include <algo/blast/api/blastp_kmer_options.hpp>
#include <../src/algo/blast/api/blast_options_local_priv.hpp>
#include <../src/algo/blast/api/blast_memento_priv.hpp>
#undef private
#undef protected
USING_NCBI_SCOPE;
USING_SCOPE(objects);
USING_SCOPE(blast);

static thread_local string s_Result;

static string s_Num(double v) { char b[40]; Uint8 x; memcpy(&x, &v, 8); snprintf(b, 40, "%016llx", (unsigned long long)x); return b; }
static string s_Str(const char* s) { return s ? string("'") + s + "'" : string("null"); }

template <class T> static void s_Bytes(const char* name, T x)
{
    s_Result += name;
    s_Result += ' ';
    const unsigned char* p = (const unsigned char*)&x;
    char b[3];
    for (size_t i = 0; i < sizeof(T); i++) { snprintf(b, 3, "%02x", p[i]); s_Result += b; }
    s_Result += '\n';
}

// Sets an option by name, also for shim_search.cpp.
void s_Set(CBlastOptions& o, const string& n, const char* v)
{
    if (n == "LookupTableType") { o.SetLookupTableType((ELookupTableType)atoi(v)); return; }
    if (n == "WordSize") { o.SetWordSize(atoi(v)); return; }
    if (n == "WordThreshold") { o.SetWordThreshold(atof(v)); return; }
    if (n == "MBTemplateLength") { o.SetMBTemplateLength((unsigned char)atoi(v)); return; }
    if (n == "MBTemplateType") { o.SetMBTemplateType((unsigned char)atoi(v)); return; }
    if (n == "LookupTableStride") { o.SetLookupTableStride((unsigned)atoll(v)); return; }
    if (n == "LookupDbFilter") { o.SetLookupDbFilter(atoi(v)!=0); return; }
    if (n == "MaxDbWordCount") { o.SetMaxDbWordCount((unsigned char)atoi(v)); return; }
    if (n == "MaskAtHash") { o.SetMaskAtHash(atoi(v)!=0); return; }
    if (n == "DustFiltering") { o.SetDustFiltering(atoi(v)!=0); return; }
    if (n == "DustFilteringLevel") { o.SetDustFilteringLevel(atoi(v)); return; }
    if (n == "DustFilteringWindow") { o.SetDustFilteringWindow(atoi(v)); return; }
    if (n == "DustFilteringLinker") { o.SetDustFilteringLinker(atoi(v)); return; }
    if (n == "SegFiltering") { o.SetSegFiltering(atoi(v)!=0); return; }
    if (n == "SegFilteringWindow") { o.SetSegFilteringWindow(atoi(v)); return; }
    if (n == "SegFilteringLocut") { o.SetSegFilteringLocut(atof(v)); return; }
    if (n == "SegFilteringHicut") { o.SetSegFilteringHicut(atof(v)); return; }
    if (n == "RepeatFiltering") { o.SetRepeatFiltering(atoi(v)!=0); return; }
    if (n == "RepeatFilteringDB") { o.SetRepeatFilteringDB((strcmp(v,"-")?v:NULL)); return; }
    if (n == "WindowMaskerTaxId") { o.SetWindowMaskerTaxId(atoi(v)); return; }
    if (n == "WindowMaskerDatabase") { o.SetWindowMaskerDatabase((strcmp(v,"-")?v:NULL)); return; }
    if (n == "ReadQualityFiltering") { o.SetReadQualityFiltering(atoi(v)!=0); return; }
    if (n == "ReadMaxFractionAmbiguous") { o.SetReadMaxFractionAmbiguous(atof(v)); return; }
    if (n == "ReadMinDimerEntropy") { o.SetReadMinDimerEntropy(atoi(v)); return; }
    if (n == "StrandOption") { o.SetStrandOption((ENa_strand)atoi(v)); return; }
    if (n == "QueryGeneticCode") { o.SetQueryGeneticCode(atoi(v)); return; }
    if (n == "WindowSize") { o.SetWindowSize(atoi(v)); return; }
    if (n == "OffDiagonalRange") { o.SetOffDiagonalRange(atoi(v)); return; }
    if (n == "XDropoff") { o.SetXDropoff(atof(v)); return; }
    if (n == "GapXDropoff") { o.SetGapXDropoff(atof(v)); return; }
    if (n == "GapXDropoffFinal") { o.SetGapXDropoffFinal(atof(v)); return; }
    if (n == "GapTrigger") { o.SetGapTrigger(atof(v)); return; }
    if (n == "GapExtnAlgorithm") { o.SetGapExtnAlgorithm((EBlastPrelimGapExt)atoi(v)); return; }
    if (n == "GapTracebackAlgorithm") { o.SetGapTracebackAlgorithm((EBlastTbackExt)atoi(v)); return; }
    if (n == "CompositionBasedStats") { o.SetCompositionBasedStats((ECompoAdjustModes)atoi(v)); return; }
    if (n == "SmithWatermanMode") { o.SetSmithWatermanMode(atoi(v)!=0); return; }
    if (n == "UnifiedP") { o.SetUnifiedP(atoi(v)); return; }
    if (n == "MaxMismatches") { o.SetMaxMismatches(atoi(v)); return; }
    if (n == "MismatchWindow") { o.SetMismatchWindow(atoi(v)); return; }
    if (n == "Chaining") { o.SetChaining(atoi(v)!=0); return; }
    if (n == "HitlistSize") { o.SetHitlistSize(atoi(v)); return; }
    if (n == "MaxNumHspPerSequence") { o.SetMaxNumHspPerSequence(atoi(v)); return; }
    if (n == "MaxHspsPerSubject") { o.SetMaxHspsPerSubject(atoi(v)); return; }
    if (n == "CullingLimit") { o.SetCullingLimit(atoi(v)); return; }
    if (n == "BestHitOverhang") { o.SetBestHitOverhang(atof(v)); return; }
    if (n == "BestHitScoreEdge") { o.SetBestHitScoreEdge(atof(v)); return; }
    if (n == "EvalueThreshold") { o.SetEvalueThreshold(atof(v)); return; }
    if (n == "CutoffScore") { o.SetCutoffScore(atoi(v)); return; }
    if (n == "PercentIdentity") { o.SetPercentIdentity(atof(v)); return; }
    if (n == "MaxEditDistance") { o.SetMaxEditDistance(atoi(v)); return; }
    if (n == "QueryCovHspPerc") { o.SetQueryCovHspPerc(atof(v)); return; }
    if (n == "MinDiagSeparation") { o.SetMinDiagSeparation(atoi(v)); return; }
    if (n == "SumStatisticsMode") { o.SetSumStatisticsMode(atoi(v)!=0); return; }
    if (n == "LongestIntronLength") { o.SetLongestIntronLength(atoi(v)); return; }
    if (n == "GappedMode") { o.SetGappedMode(atoi(v)!=0); return; }
    if (n == "MaskLevel") { o.SetMaskLevel(atoi(v)); return; }
    if (n == "ComplexityAdjMode") { o.SetComplexityAdjMode(atoi(v)!=0); return; }
    if (n == "LowScorePerc") { o.SetLowScorePerc(atof(v)); return; }
    if (n == "Paired") { o.SetPaired(atoi(v)!=0); return; }
    if (n == "SpliceAlignments") { o.SetSpliceAlignments(atoi(v)!=0); return; }
    if (n == "MatrixName") { o.SetMatrixName((strcmp(v,"-")?v:NULL)); return; }
    if (n == "MatchReward") { o.SetMatchReward(atoi(v)); return; }
    if (n == "MismatchPenalty") { o.SetMismatchPenalty(atoi(v)); return; }
    if (n == "GapOpeningCost") { o.SetGapOpeningCost(atoi(v)); return; }
    if (n == "GapExtensionCost") { o.SetGapExtensionCost(atoi(v)); return; }
    if (n == "FrameShiftPenalty") { o.SetFrameShiftPenalty(atoi(v)); return; }
    if (n == "OutOfFrameMode") { o.SetOutOfFrameMode(atoi(v)!=0); return; }
    if (n == "DbLength") { o.SetDbLength((Int8)atoll(v)); return; }
    if (n == "DbSeqNum") { o.SetDbSeqNum((unsigned)atoll(v)); return; }
    if (n == "EffectiveSearchSpace") { o.SetEffectiveSearchSpace((Int8)atoll(v)); return; }
    if (n == "DbGeneticCode") { o.SetDbGeneticCode(atoi(v)); return; }
    if (n == "InclusionThreshold") { o.SetInclusionThreshold(atof(v)); return; }
    if (n == "PseudoCount") { o.SetPseudoCount(atoi(v)); return; }
    if (n == "IgnoreMsaMaster") { o.SetIgnoreMsaMaster(atoi(v)!=0); return; }
    if (n == "DomainInclusionThreshold") { o.SetDomainInclusionThreshold(atof(v)); return; }
    abort();
}

static void s_Dump(CBlastOptions& o)
{
    s_Result += "Program " + NStr::IntToString(o.GetProgram()) + " " + NStr::IntToString(o.GetProgramType()) + " " + NStr::IntToString(o.IsIterativeSearch()) + "\n";
    s_Result += "LookupTableType " + NStr::Int8ToString((Int8)o.GetLookupTableType()) + "\n";
    s_Result += "WordSize " + NStr::Int8ToString((Int8)o.GetWordSize()) + "\n";
    s_Result += "WordThreshold " + s_Num(o.GetWordThreshold()) + "\n";
    s_Result += "MBTemplateLength " + NStr::Int8ToString((Int8)o.GetMBTemplateLength()) + "\n";
    s_Result += "MBTemplateType " + NStr::Int8ToString((Int8)o.GetMBTemplateType()) + "\n";
    s_Result += "LookupTableStride " + NStr::Int8ToString((Int8)o.GetLookupTableStride()) + "\n";
    s_Result += "LookupDbFilter " + NStr::Int8ToString((Int8)o.GetLookupDbFilter()) + "\n";
    s_Result += "MaxDbWordCount " + NStr::Int8ToString((Int8)o.GetMaxDbWordCount()) + "\n";
    s_Result += "MaskAtHash " + NStr::Int8ToString((Int8)o.GetMaskAtHash()) + "\n";
    s_Result += "DustFiltering " + NStr::Int8ToString((Int8)o.GetDustFiltering()) + "\n";
    s_Result += "DustFilteringLevel " + NStr::Int8ToString((Int8)o.GetDustFilteringLevel()) + "\n";
    s_Result += "DustFilteringWindow " + NStr::Int8ToString((Int8)o.GetDustFilteringWindow()) + "\n";
    s_Result += "DustFilteringLinker " + NStr::Int8ToString((Int8)o.GetDustFilteringLinker()) + "\n";
    s_Result += "SegFiltering " + NStr::Int8ToString((Int8)o.GetSegFiltering()) + "\n";
    s_Result += "SegFilteringWindow " + NStr::Int8ToString((Int8)o.GetSegFilteringWindow()) + "\n";
    s_Result += "SegFilteringLocut " + s_Num(o.GetSegFilteringLocut()) + "\n";
    s_Result += "SegFilteringHicut " + s_Num(o.GetSegFilteringHicut()) + "\n";
    s_Result += "RepeatFiltering " + NStr::Int8ToString((Int8)o.GetRepeatFiltering()) + "\n";
    s_Result += "RepeatFilteringDB " + s_Str(o.GetRepeatFilteringDB()) + "\n";
    s_Result += "WindowMaskerTaxId " + NStr::Int8ToString((Int8)o.GetWindowMaskerTaxId()) + "\n";
    s_Result += "WindowMaskerDatabase " + s_Str(o.GetWindowMaskerDatabase()) + "\n";
    s_Result += "ReadQualityFiltering " + NStr::Int8ToString((Int8)o.GetReadQualityFiltering()) + "\n";
    s_Result += "ReadMaxFractionAmbiguous " + s_Num(o.GetReadMaxFractionAmbiguous()) + "\n";
    s_Result += "ReadMinDimerEntropy " + NStr::Int8ToString((Int8)o.GetReadMinDimerEntropy()) + "\n";
    s_Result += "StrandOption " + NStr::Int8ToString((Int8)o.GetStrandOption()) + "\n";
    s_Result += "QueryGeneticCode " + NStr::Int8ToString((Int8)o.GetQueryGeneticCode()) + "\n";
    s_Result += "WindowSize " + NStr::Int8ToString((Int8)o.GetWindowSize()) + "\n";
    s_Result += "OffDiagonalRange " + NStr::Int8ToString((Int8)o.GetOffDiagonalRange()) + "\n";
    s_Result += "XDropoff " + s_Num(o.GetXDropoff()) + "\n";
    s_Result += "GapXDropoff " + s_Num(o.GetGapXDropoff()) + "\n";
    s_Result += "GapXDropoffFinal " + s_Num(o.GetGapXDropoffFinal()) + "\n";
    s_Result += "GapTrigger " + s_Num(o.GetGapTrigger()) + "\n";
    s_Result += "GapExtnAlgorithm " + NStr::Int8ToString((Int8)o.GetGapExtnAlgorithm()) + "\n";
    s_Result += "GapTracebackAlgorithm " + NStr::Int8ToString((Int8)o.GetGapTracebackAlgorithm()) + "\n";
    s_Result += "CompositionBasedStats " + NStr::Int8ToString((Int8)o.GetCompositionBasedStats()) + "\n";
    s_Result += "SmithWatermanMode " + NStr::Int8ToString((Int8)o.GetSmithWatermanMode()) + "\n";
    s_Result += "UnifiedP " + NStr::Int8ToString((Int8)o.GetUnifiedP()) + "\n";
    s_Result += "MaxMismatches " + NStr::Int8ToString((Int8)o.GetMaxMismatches()) + "\n";
    s_Result += "MismatchWindow " + NStr::Int8ToString((Int8)o.GetMismatchWindow()) + "\n";
    s_Result += "Chaining " + NStr::Int8ToString((Int8)o.GetChaining()) + "\n";
    s_Result += "HitlistSize " + NStr::Int8ToString((Int8)o.GetHitlistSize()) + "\n";
    s_Result += "MaxNumHspPerSequence " + NStr::Int8ToString((Int8)o.GetMaxNumHspPerSequence()) + "\n";
    s_Result += "MaxHspsPerSubject " + NStr::Int8ToString((Int8)o.GetMaxHspsPerSubject()) + "\n";
    s_Result += "CullingLimit " + NStr::Int8ToString((Int8)o.GetCullingLimit()) + "\n";
    s_Result += "BestHitOverhang " + s_Num(o.GetBestHitOverhang()) + "\n";
    s_Result += "BestHitScoreEdge " + s_Num(o.GetBestHitScoreEdge()) + "\n";
    s_Result += "EvalueThreshold " + s_Num(o.GetEvalueThreshold()) + "\n";
    s_Result += "CutoffScore " + NStr::Int8ToString((Int8)o.GetCutoffScore()) + "\n";
    s_Result += "PercentIdentity " + s_Num(o.GetPercentIdentity()) + "\n";
    s_Result += "MaxEditDistance " + NStr::Int8ToString((Int8)o.GetMaxEditDistance()) + "\n";
    s_Result += "QueryCovHspPerc " + s_Num(o.GetQueryCovHspPerc()) + "\n";
    s_Result += "MinDiagSeparation " + NStr::Int8ToString((Int8)o.GetMinDiagSeparation()) + "\n";
    s_Result += "SumStatisticsMode " + NStr::Int8ToString((Int8)o.GetSumStatisticsMode()) + "\n";
    s_Result += "LongestIntronLength " + NStr::Int8ToString((Int8)o.GetLongestIntronLength()) + "\n";
    s_Result += "GappedMode " + NStr::Int8ToString((Int8)o.GetGappedMode()) + "\n";
    s_Result += "MaskLevel " + NStr::Int8ToString((Int8)o.GetMaskLevel()) + "\n";
    s_Result += "ComplexityAdjMode " + NStr::Int8ToString((Int8)o.GetComplexityAdjMode()) + "\n";
    s_Result += "LowScorePerc " + s_Num(o.GetLowScorePerc()) + "\n";
    s_Result += "Paired " + NStr::Int8ToString((Int8)o.GetPaired()) + "\n";
    s_Result += "SpliceAlignments " + NStr::Int8ToString((Int8)o.GetSpliceAlignments()) + "\n";
    s_Result += "MatrixName " + s_Str(o.GetMatrixName()) + "\n";
    s_Result += "MatchReward " + NStr::Int8ToString((Int8)o.GetMatchReward()) + "\n";
    s_Result += "MismatchPenalty " + NStr::Int8ToString((Int8)o.GetMismatchPenalty()) + "\n";
    s_Result += "GapOpeningCost " + NStr::Int8ToString((Int8)o.GetGapOpeningCost()) + "\n";
    s_Result += "GapExtensionCost " + NStr::Int8ToString((Int8)o.GetGapExtensionCost()) + "\n";
    s_Result += "FrameShiftPenalty " + NStr::Int8ToString((Int8)o.GetFrameShiftPenalty()) + "\n";
    s_Result += "OutOfFrameMode " + NStr::Int8ToString((Int8)o.GetOutOfFrameMode()) + "\n";
    s_Result += "DbLength " + NStr::Int8ToString((Int8)o.GetDbLength()) + "\n";
    s_Result += "DbSeqNum " + NStr::Int8ToString((Int8)o.GetDbSeqNum()) + "\n";
    s_Result += "EffectiveSearchSpace " + NStr::Int8ToString((Int8)o.GetEffectiveSearchSpace()) + "\n";
    s_Result += "DbGeneticCode " + NStr::Int8ToString((Int8)o.GetDbGeneticCode()) + "\n";
    s_Result += "InclusionThreshold " + s_Num(o.GetInclusionThreshold()) + "\n";
    s_Result += "PseudoCount " + NStr::Int8ToString((Int8)o.GetPseudoCount()) + "\n";
    s_Result += "IgnoreMsaMaster " + NStr::Int8ToString((Int8)o.GetIgnoreMsaMaster()) + "\n";
    s_Result += "DomainInclusionThreshold " + s_Num(o.GetDomainInclusionThreshold()) + "\n";
    char* f = o.GetFilterString();
    s_Result += "FilterString " + s_Str(f) + "\n";
    free(f);
    s_Result += "PHIPattern " + s_Str(o.GetPHIPattern()) + "\n";
    s_Result += "SubjectBestHit " + NStr::IntToString(o.GetSubjectBestHit()) + "\n";
    vector<double> c = o.GetCutoffScoreCoeffs();
    s_Result += "CutoffScoreCoeffs " + s_Num(c[0]) + " " + s_Num(c[1]) + "\n";
    s_Result += "Index " + NStr::IntToString(o.GetUseIndex()) + NStr::IntToString(o.GetForceIndex()) + NStr::IntToString(o.GetMBIndexLoaded()) + o.GetIndexName() + "\n";
    s_Result += "Remote " + o.m_ProgramName + " " + o.m_ServiceName + " " + NStr::IntToString(o.GetDefaultsMode()) + NStr::IntToString(o.GetLocality()) + "\n";
    LookupTableOptions lut = *o.GetLutOpts(); lut.phi_pattern = NULL;
    s_Bytes("lut", lut);
    s_Bytes("word", *o.GetInitWordOpts());
    s_Bytes("extn", *o.GetExtnOpts());
    BlastHitSavingOptions hit = *o.GetHitSaveOpts(); hit.hsp_filt_opt = NULL;
    s_Bytes("hit", hit);
    if (BlastHSPFilteringOptions* p = o.GetHitSaveOpts()->hsp_filt_opt) {
        s_Result += "filt " + NStr::IntToString(p->best_hit_stage) + " " + NStr::IntToString(p->culling_stage);
        if (p->subject_besthit_opts) s_Result += " " + NStr::UIntToString(p->subject_besthit_opts->max_range_diff);
        s_Result += "\n";
    }
    s_Bytes("psi", *o.GetPSIBlastOpts());
    s_Bytes("delta", *(PSIBlastOptions*)o.m_Local->m_DeltaBlastOpts);
    s_Bytes("db", *o.GetDbOpts());
    BlastScoringOptions sc = *o.GetScoringOpts(); s_Result += "path " + s_Str(sc.matrix_path) + "\n"; sc.matrix = sc.matrix_path = NULL;
    s_Bytes("scoring", sc);
    BlastEffectiveLengthsOptions* e = o.GetEffLenOpts();
    for (int i = 0; i < e->num_searchspaces; i++) s_Result += NStr::Int8ToString(e->searchsp_eff[i]) + " ";
    s_Result += "\n";
    if (CBlast4_parameters* p = o.GetBlast4AlgoOpts()) {
        ostringstream os;
        os << MSerial_AsnText << *p;
        s_Result += os.str();
    }
}

static void s_Handle(CBlastOptionsHandle& h, const string& n, const char* v)
{
    CBlastNucleotideOptionsHandle* nucl = dynamic_cast<CBlastNucleotideOptionsHandle*>(&h);
    CBlastProteinOptionsHandle* prot = dynamic_cast<CBlastProteinOptionsHandle*>(&h);
    CDiscNucleotideOptionsHandle* disc = dynamic_cast<CDiscNucleotideOptionsHandle*>(&h);
    CMagicBlastOptionsHandle* magic = dynamic_cast<CMagicBlastOptionsHandle*>(&h);
    CBlastpKmerOptionsHandle* kmer = dynamic_cast<CBlastpKmerOptionsHandle*>(&h);
    s_Result += "classes " + NStr::IntToString(!!nucl) + NStr::IntToString(!!prot) + NStr::IntToString(!!disc) + NStr::IntToString(!!magic)
        + NStr::IntToString(!!kmer) + NStr::IntToString(!!dynamic_cast<CBlastAdvancedProteinOptionsHandle*>(&h)) + "\n";
    if (n == "Defaults") h.SetDefaults();
    else if (n == "DoneDefaults") h.DoneDefaults();
    else if (n == "WordSize") {
        if (disc) disc->SetWordSize(atoi(v)); else if (nucl) nucl->SetWordSize(atoi(v));
        else if (prot) prot->SetWordSize(atoi(v)); else if (magic) magic->SetWordSize(atoi(v));
    }
    else if (n == "Blastn") { if (disc) disc->SetTraditionalBlastnDefaults(); else if (nucl) nucl->SetTraditionalBlastnDefaults(); }
    else if (n == "Megablast") { if (nucl) nucl->SetTraditionalMegablastDefaults(); }
    else if (n == "VecScreen") { if (nucl) nucl->SetVecScreenDefaults(); }
    else if (n == "Kmer") { if (kmer) s_Result += s_Num(kmer->GetThresh()) + " " + NStr::IntToString(kmer->GetMinHits()) + " " + NStr::IntToString(kmer->GetCandidateSeqs()) + "\n"; }
    else abort();
}

extern "C" const char* cxx_options(const char* script, size_t len, size_t* n)
{
    s_Result.erase();
    list<string> lines;
    NStr::Split(CTempString(script, len), "\n", lines);
    CRef<CBlastOptionsHandle> h;
    ITERATE (list<string>, it, lines) {
        if (it->empty()) continue;
        char cmd = (*it)[0];
        string a, b;
        if (it->size() > 2) NStr::SplitInTwo(it->substr(2), " ", a, b);
        CBlastOptions* o = h.Empty() ? NULL : &h->SetOptions();
        s_Result += "> " + *it + "\n";
        try {
            switch (cmd) {
            case 'P': h.Reset(CBlastOptionsFactory::Create(EProgram(atoi(a.c_str())), CBlastOptions::EAPILocality(atoi(b.c_str())))); break;
            case 'T': h.Reset(CBlastOptionsFactory::CreateTask(a, CBlastOptions::EAPILocality(atoi(b.c_str())))); break;
            case 'S': s_Set(*o, a, b.c_str()); break;
            case 'p': o->SetProgram(EProgram(atoi(a.c_str()))); break;
            case 'H': s_Handle(*h, a, b.c_str()); break;
            case 'F': o->SetFilterString(b.c_str(), a == "1"); break;
            case 'Q': o->SetPHIPattern(b == "-" ? NULL : b.c_str(), a == "1"); break;
            case 'B': o->SetSubjectBestHit(); break;
            case 'X': o->SetUseIndex(a[0] == '1', b, a[1] == '1', a[2] == '1'); o->SetMBIndexLoaded(a[3] == '1'); break;
            case 'c': o->SetCutoffScoreCoeffs(vector<double>{atof(a.c_str()), atof(b.c_str())}); break;
            case 'e': { vector<Int8> v; list<string> w; NStr::Split(b, " ", w); ITERATE (list<string>, i, w) v.push_back(NStr::StringToInt8(*i)); o->SetEffectiveSearchSpace(v); break; }
            case 'm': { CEffectiveSearchSpacesMemento m(o); o->SetEffectiveSearchSpace(Int8(12345)); s_Dump(*o); } s_Dump(*o); break;
            case 'V': s_Result += NStr::IntToString(h->Validate()) + "\n"; break;
            case 'D': s_Dump(*o); break;
            case 'C': { CRef<CBlastOptions> c = o->Clone(); s_Dump(*c); s_Result += NStr::IntToString(*c == *o);
                        c->SetHitlistSize(c->GetHitlistSize() + 1); s_Result += NStr::IntToString(*c == *o) + "\n"; break; }
            default: abort();
            }
        }
        catch (const CBlastException& e) {
            s_Result += string("throw ") + e.GetType() + " " + NStr::IntToString(e.GetErrCode()) + " " + e.GetMsg() + "\n";
        }
    }
    *n = s_Result.size();
    return s_Result.data();
}

// Names of programs and tasks, genetic codes, names of options.
extern "C" const char* cxx_option_names(size_t* n)
{
    s_Result.erase();
    for (int i = 0; i < 4; i++) {
        set<string> t = CBlastOptionsFactory::GetTasks(CBlastOptionsFactory::ETaskSets(i));
        ITERATE (set<string>, it, t) {
            s_Result += *it + ": " + CBlastOptionsFactory::GetDocumentation(*it) + " ";
            try { s_Result += NStr::IntToString(ProgramNameToEnum(*it)); }
            catch (const CException& e) { s_Result += e.GetMsg(); }
            s_Result += "\n";
        }
    }
    for (int i = 0; i < eBlastProgramMax; i++) s_Result += NStr::IntToString(EProgramToEBlastProgramType(EProgram(i))) + "\n";
    for (int i = 1; i < eKBlastp; i++) s_Result += EProgramToTaskName(EProgram(i)) + "\n";
    static const int kTypes[] = {eBlastTypeBlastp, eBlastTypeBlastn, eBlastTypeBlastx, eBlastTypeTblastn, eBlastTypeTblastx, eBlastTypePsiBlast,
        eBlastTypePsiTblastn, eBlastTypeRpsBlast, eBlastTypeRpsTblastn, eBlastTypePhiBlastp, eBlastTypePhiBlastn, eBlastTypeMapping, eBlastTypeUndefined};
    for (int t : kTypes) s_Result += Blast_ProgramNameFromType(EBlastProgramType(t)) + "\n";
    for (int i = -1; i < 40; i++) {
        TAutoUint1ArrayPtr p = FindGeneticCode(i);
        for (int j = 0; p.get() && j < 64; j++) s_Result += char('A' + p.get()[j]);
        s_Result += "\n";
    }
    for (int i = eBlastOpt_Program; i < eBlastOpt_MaxValue; i++)
        s_Result += CBlast4Field::GetName(EBlastOptIdx(i)) + " " + NStr::IntToString(CBlast4Field::Get(EBlastOptIdx(i)).GetType()) + "\n";
    *n = s_Result.size();
    return s_Result.data();
}
