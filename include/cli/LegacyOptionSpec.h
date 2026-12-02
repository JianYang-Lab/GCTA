#ifndef CLI_LEGACY_OPTION_SPEC_H
#define CLI_LEGACY_OPTION_SPEC_H

#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include <string>
#include <vector>

namespace cli {

enum class LegacyOptionId {
    ThreadNum,
    Threads,
    RawFiles,
    RawSummary,
    GenCall,
    Bfile,
    Mbfile,
    MakeBed,
    Bfile2,
    DosageMach,
    DosageMachGz,
    DosageBeagle,
    ImputRsq,
    UpdateImputRsq,
    UpdateFreq,
    UpdateRefAllele,
    Keep,
    Remove,
    UpdateSex,
    Chr,
    AutosomeNum,
    Autosome,
    Extract,
    Exclude,
    ExtractSnp,
    ExcludeSnp,
    ExtractRegionSnp,
    ExcludeRegionSnp,
    ExtractRegionBp,
    ExcludeRegionBp,
    Maf,
    MaxMaf,
    Out,
    FreqV1,
    Freq,
    Ssq,
    Recode,
    RecodeNomiss,
    RecodeStd,
    SaveRam,
    Mgrm,
    MgrmBin,
    MgrmGz,
    Grm,
    GrmBin,
    GrmGz,
    RmHighLd,
    MakeGrm,
    MakeGrmV1,
    MakeGrmBin,
    MakeGrmGz,
    MakeGrmAlg,
    MakeGrmF3,
    MakeGrmDV1,
    MakeGrmDBin,
    MakeGrmDGz,
    Dominance,
    MakeGrmXchr,
    MakeGrmXchrBin,
    MakeGrmXchrGz,
    MakeGrmInbred,
    MakeGrmInbredBin,
    MakeGrmInbredGz,
    GrmAdj,
    Dc,
    GrmCutoff,
    GrmCutoffV1,
    MakeBK,
    Pca,
    GrmAlign,
    Paa,
    Ibc,
    IbcAll,
    PcLoading,
    ProjectLoading,
    GwasAdjPc,
    GwasAdjPcWind,
    Fst,
    SubPopu,
    Ld,
    LdStep,
    LdWind,
    LdPruningWind,
    MakeGrmWtWind,
    LdSig,
    LdI,
    LdPruning,
    LdScore,
    LdScoreAdj,
    LdScoreMulti,
    LdRsqCutoff,
    LdMaxRsq,
    LdScoreRegion,
    LdFile,
    SimuQt,
    SimuCc,
    SimuRep,
    SimuHsq,
    SimuK,
    SimuCausalLoci,
    SimuEmbayesb,
    SimuOuputCausal,
    SimuSeed,
    SimuEffMod,
    HapmapGenetDst
};

struct LegacyGeneralOptions {
    bool threadFlag = false;
    int threadNum;
    std::string rawFilenameFile;
    std::string rawSummaryFile;
    double gcCutoff = 0.7;

    LegacyGeneralOptions();
};

struct LegacyDataOptions {
    std::string bfile;
    std::string bfile2;
    std::string bfileList;
    std::string updateSexFile;
    std::string updateFreqFile;
    std::string updateRefAFile;
    std::string keepIndiFile;
    std::string removeIndiFile;
    std::string extractSnpFile;
    std::string excludeSnpFile;
    std::string extractSnpName;
    std::string excludeSnpName;
    std::string out = "gcta";

    bool snpMajor = false;
    bool makeBedFlag = false;
    bool doseMachFlag = false;
    bool doseMachGzFlag = false;
    bool doseBeagleFlag = false;
    bool bfile2Flag = false;
    bool outFreqFlag = false;
    bool outSsqFlag = false;
    bool refA = false;
    bool recode = false;
    bool recodeNomiss = false;
    bool recodeStd = false;
    bool saveRam = false;
    bool autosomeFlag = false;

    int bfileFlag = 0;
    int autosomeNum = 22;
    int extractChrStart = 0;
    int extractChrEnd = 0;
    int extractRegionChr = 0;
    int extractRegionBp = 0;
    int extractRegionWind = 0;
    int excludeRegionChr = 0;
    int excludeRegionBp = 0;
    int excludeRegionWind = 0;

    std::string doseFile;
    std::string doseInfoFile;
    std::string updateImpRsqFile;

    double maf = 0.0;
    double maxMaf = 0.0;
    double doseRsqCutoff = 0.0;

    std::vector<std::string> multiBfiles;
};

struct LegacyGrmOptions {
    bool ibc = false;
    bool ibcAll = false;
    bool grmFlag = false;
    bool grmBinFlag = true;
    bool mGrmFlag = false;
    bool mGrmBinFlag = true;
    bool makeGrmFlag = false;
    bool makeGrmInbredFlag = false;
    bool dominanceFlag = false;
    bool makeGrmXcharFlag = false;
    bool grmOutBinFlag = true;
    bool makeGrmF3Flag = false;
    bool alignGrmFlag = false;
    bool pcaFlag = false;

    double grmAdjFac = -2.0;
    double grmCutoff = -2.0;
    double rmHighLdCutoff = -1.0;
    double bKThreshold = -10.0;

    int dosageCompen = -2;
    int outPcNum = 20;
    int makeGrmMtd = 0;

    std::string grmFile;
};

struct LegacyPopulationOptions {
    std::string paaFile;
    std::string pcFile;
    std::string projectFile;
    std::string pcadjustListFile;
    std::string subpopuFile;

    bool pclFlag = false;
    bool projectFlag = false;
    bool gwasDataFlag = false;
    bool gwasAdjPcFlag = false;
    bool fstFlag = false;

    int projectN = 0;
    int pcAdjWindSize = 10000;
};

struct LegacyLdOptions {
    std::string ldFile;
    std::string ldScoreMultiFile;

    bool ld = false;
    bool ldSearch = false;
    bool ldI = false;
    bool ldScoreFlag = false;
    bool ldMaxRsqFlag = false;
    bool ldMeanRsqSegFlag = false;
    bool ldscoreAdjFlag = false;

    int ldStep = 10;

    double ldWind = 1e7;
    double ldSig = 0.05;
    double ldPruneRsq = -1.0;
    double ldRsqCutoff = 0.0;
    double ldSeg = 1e5;
};

struct LegacySimulationOptions {
    bool simuQtFlag = false;
    bool simuCc = false;
    bool simuEmbFlag = false;
    bool simuOutputCausal = false;
    bool hapmapGenetDst = false;

    int simuRep = 1;
    int simuCaseNum = 0;
    int simuControlNum = 0;
    int simuEffMod = 0;

    double simuH2 = 0.1;
    double simuK = 0.1;
    double simuSeed;

    std::string simuCausal;
    std::string hapmapGenetDstFile;

    LegacySimulationOptions();
};

const OptionRegistry &legacyOptionRegistry();
void applyLegacyGeneralOption(LegacyGeneralOptions &options,
                              const ParsedOption &option);
void applyLegacyDataOption(LegacyDataOptions &options,
                           LegacyGeneralOptions &general,
                           const ParsedOption &option);
void applyLegacyGrmOption(LegacyGrmOptions &options,
                          LegacyGeneralOptions &general,
                          const ParsedOption &option);
void applyLegacyPopulationOption(LegacyPopulationOptions &options,
                                 LegacyGrmOptions &grm,
                                 LegacyGeneralOptions &general,
                                 const ParsedOption &option);
void applyLegacyLdOption(LegacyLdOptions &options,
                         LegacyGeneralOptions &general,
                         const ParsedOption &option);
void applyLegacySimulationOption(LegacySimulationOptions &options,
                                 const ParsedOption &option);

}

#endif
