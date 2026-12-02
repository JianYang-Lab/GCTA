/*
 * GCTA: a tool for Genome-wide Complex Trait Analysis
 *
 * GCTA options
 *
 * 2010-Present by Jian Yang <jian.yang.qt@gmail.com> and others
 *
 * This file is distributed under the GNU General Public
 * License, Version 3.  Please see the file LICENSE for more
 * details
 *
 */

#include "cli/LegacyOptions.h"

#include "analysis/reml/BivariateREMLWorkflow.h"
#include "analysis/cojo/COJOWorkflow.h"
#include "analysis/grm/DenseGRM.h"
#include "analysis/grm/GRMAlignment.h"
#include "analysis/grm/GRMConstructionWorkflow.h"
#include "analysis/grm/GRMConversion.h"
#include "analysis/grm/GRMMerge.h"
#include "analysis/grm/GRMPruning.h"
#include "analysis/grm/GRMWorkflow.h"
#include "analysis/simulation/GWASSimulationWorkflow.h"
#include "analysis/population/GeneticDistance.h"
#include "analysis/he/HEAnalysis.h"
#include "analysis/ld/LDWorkflow.h"
#include "analysis/fastbat/MBATWorkflow.h"
#include "analysis/mlma/MLMAWorkflow.h"
#include "analysis/pca/PCA.h"
#include "analysis/pca/PCAdjustWorkflow.h"
#include "analysis/pca/PCProjectWorkflow.h"
#include "analysis/population/PopulationWorkflow.h"
#include "analysis/fastbat/SBATWorkflow.h"
#include "analysis/reml/SNPBLUPWorkflow.h"
#include "analysis/reml/UnivariateREMLWorkflow.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include "individual/GenotypeData.h"
#include "individual/formats/RawIllumina.h"

#include "infra/Logger.h"

#include <cstring>
#include <ostream>
#include <sstream>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

namespace {

struct LegacyInvocation {
    cli::LegacyGeneralOptions general;
    cli::LegacyDataOptions data;
    cli::LegacyGrmOptions grm;
    cli::LegacyPopulationOptions population;
    cli::LegacyLdOptions ld;
    cli::LegacySimulationOptions simulation;
    cli::LegacyRemlOptions reml;
    cli::LegacyCojoOptions cojo;
    cli::LegacyMlmaOptions mlma;
    cli::LegacyBatOptions bat;
};

constexpr double freq_thresh = 0.2;

LegacyInvocation parseLegacyInvocation(int option_num, char* option_str[]) {
    LegacyInvocation invocation;

    int argc = option_num;
    std::vector<char*> argv(option_num + 2);
    for (int i = 0; i < option_num; i++) argv[i] = option_str[i];
    argv[option_num] = const_cast<char*>("gcta");
    argv[option_num + 1] = const_cast<char*>("gcta");
    LOGGER << "Accepted options:" << std::endl;
    for (int i = 1; i < argc; i++) {
        if (cli::legacyOptionRegistry().find(argv[i]) != nullptr) {
            const cli::ParseResult parsed = cli::parseCommandLine(
                cli::legacyOptionRegistry(), argc - i + 1, argv.data() + i - 1,
                cli::UnknownOptionPolicy::Stop);
            for (const cli::ParsedOption& parsedOption : parsed.options) {
                if (parsedOption.id >= static_cast<cli::OptionId>(
                                           cli::LegacyOptionId::FastBatLdCutoff)) {
                    cli::applyLegacyBatOption(invocation.bat, invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::CojoFile)) {
                    cli::applyLegacyCojoOption(invocation.cojo, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Mlma)) {
                    cli::applyLegacyMlmaOption(invocation.mlma, invocation.reml,
                                               invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::RemlBivar)) {
                    cli::applyLegacyBivarRemlOption(invocation.reml, invocation.general,
                                                    parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::HeReg)) {
                    cli::applyLegacyRemlOption(invocation.reml, invocation.grm,
                                               invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::SimuQt)) {
                    cli::applyLegacySimulationOption(invocation.simulation, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Ld)) {
                    cli::applyLegacyLdOption(invocation.ld, invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Paa)) {
                    cli::applyLegacyPopulationOption(invocation.population, invocation.grm,
                                                     invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Mgrm)) {
                    cli::applyLegacyGrmOption(invocation.grm, invocation.general, parsedOption);
                } else if (parsedOption.id >= static_cast<cli::OptionId>(
                                                  cli::LegacyOptionId::Bfile)) {
                    cli::applyLegacyDataOption(invocation.data, invocation.general, parsedOption);
                } else {
                    cli::applyLegacyGeneralOption(invocation.general, parsedOption);
                }
            }
            if (!parsed.unknownIndex.has_value()) break;
            i += static_cast<int>(*parsed.unknownIndex) - 2;
            continue;
        }
        if (strcmp(argv[i], "gcta") == 0) break;
        else {
            std::stringstream errmsg;
            errmsg << "\n  invalid option \"" << argv[i] << "\".\n";
            LOGGER.e(0, errmsg.str());
        }
    }
    return invocation;
}

void validateLegacyInvocation(LegacyInvocation& invocation) {
    // conflicted options
    LOGGER << std::endl;
    if (invocation.data.bfile2Flag && !invocation.data.bfileFlag) LOGGER.e(0, "the option --bfile2 should always go with the option --bfile.");
    if (invocation.data.bfileFlag && invocation.grm.grmCutoff > -1.0) LOGGER.e(0, "the --grm-cutoff option is invalid when used in combination with the --bfile option.");
    if (invocation.grm.mGrmFlag) {
        if (invocation.grm.grmFlag) {
            invocation.grm.grmFlag = false;
            LOGGER << "Warning: --grm option suppressed by the --mgrm option." << std::endl;
        }
        if (invocation.grm.grmCutoff > -1.0) {
            invocation.grm.grmCutoff = -2.0;
            LOGGER << "Warning: --grm-cutoff option suppressed by the --mgrm option." << std::endl;
        }
    }
    if (invocation.grm.pcaFlag) {
        if (invocation.grm.grmAdjFac > -1.0) {
            invocation.grm.grmAdjFac = -2.0;
            LOGGER << "Warning: --grm-adj option suppressed by the --pca option." << std::endl;
        } else if (invocation.grm.dosageCompen > -1) {
            invocation.grm.grmAdjFac = -2;
            LOGGER << "Warning: --dosage-compen option suppressed by the --pca option." << std::endl;
        }
    }
    if (!invocation.reml.gxeFile.empty() && !invocation.grm.grmFlag && !invocation.grm.mGrmFlag) {
        LOGGER << "Warning: --gxe option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml.gxeFile = "";
    }
    if (invocation.reml.predRandEff && !invocation.grm.grmFlag && !invocation.grm.mGrmFlag) {
        LOGGER << "Warning: --reml-pred-rand option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml.predRandEff = false;
    }
    if (invocation.reml.cvBlup && !invocation.grm.grmFlag && !invocation.grm.mGrmFlag) {
        LOGGER << "Warning: --cvblup option is ignored because there is no --grm or --mgrm option specified." << std::endl;
        invocation.reml.cvBlup = false;
    }
    if (invocation.reml.cvBlup && invocation.reml.predRandEff) {
        LOGGER << "Warning: --reml-pred-rand options is ignored because --cvblup does more than this option" << std::endl;
        invocation.reml.predRandEff = false;
    }

    if (invocation.grm.dosageCompen > -1 && invocation.data.updateSexFile.empty()) LOGGER.e(0, "you need to specify the sex information for the individuals by the option --update-sex because of the use of the –dc option.");
    if (invocation.data.bfile2Flag && invocation.data.updateFreqFile.empty()) LOGGER.e(0, "you need to update the allele frequency by the option --update-freq because there are two datasets.");
    if ((invocation.data.doseBeagleFlag || invocation.data.doseMachFlag || invocation.data.doseMachGzFlag) && invocation.grm.dominanceFlag) LOGGER.e(0, "unable to calculate the GRM for dominance effect using imputed dosage data.");
    if (invocation.grm.makeGrmXcharFlag && invocation.grm.dominanceFlag) LOGGER.e(0, "unable to calculate the GRM for dominance effect for the X chromosome.");
    if (invocation.mlma.mlmaFlag || invocation.mlma.mlmaLocoFlag) {
        if (!invocation.reml.gxeFile.empty()) LOGGER << "Warning: the option --gxe option is disabled in this analysis." << std::endl;
        if (!invocation.data.updateSexFile.empty()) LOGGER << "Warning: the option --update-sex option is disabled in this analysis." << std::endl;
        if (invocation.grm.grmAdjFac > -1.0) LOGGER << "Warning: the option --grm-adj option is disabled in this analysis." << std::endl;
        if (invocation.grm.dosageCompen > -1.0) LOGGER << "Warning: the option --dc option is disabled in this analysis." << std::endl;
        if (invocation.reml.estFixEff) LOGGER << "Warning: the option --reml-est-fix option is disabled in this analysis." << std::endl;
        if (invocation.reml.estFixEffVar) LOGGER << "Warning: the option --reml-est-fix-varcov option is disabled in this analysis." << std::endl;
        if (invocation.reml.predRandEff) LOGGER << "Warning: the option --reml-pred-rand option is disabled in this analysis." << std::endl;
        if (invocation.reml.cvBlup) LOGGER << "Warning: the option --cvblup option is disabled in this analysis." << std::endl;
        if (invocation.reml.remlLrtFlag) LOGGER << "Warning: the option --reml-lrt option is disabled in this analysis." << std::endl;
    }
    if (invocation.reml.bivarRemlFlag && invocation.reml.prevalenceFlag) LOGGER.e(0, "--prevalence option is not compatible with --reml-bivar option. Please check the --reml-bivar-prevalence option!");

    if (invocation.population.pclFlag && invocation.population.gwasDataFlag) {
        invocation.population.pclFlag = false;
        invocation.population.gwasAdjPcFlag = true;
        invocation.general.threadFlag = false;
    }
    // OpenMP
    if (invocation.general.threadFlag) {
        if (invocation.general.threadNum == 1) LOGGER << "Note: This is a multi-thread program. You could specify the number of threads by the --thread-num option to speed up the computation if there are multiple processors in your machine." << std::endl;
        else LOGGER << "Note: the program will be running on " << invocation.general.threadNum << " threads." << std::endl;
    }

    // set autosome
    if (invocation.data.autosomeFlag) {
        if (invocation.data.extractChrStart == invocation.data.extractChrEnd && invocation.data.extractChrStart != 0) {
            LOGGER << "Warning: --autosome option omitted. You have specified the chromosome to analysis." << std::endl;
        } else {
            invocation.data.extractChrStart = 1;
            invocation.data.extractChrEnd = invocation.data.autosomeNum;
        }
    }
    if (invocation.grm.makeGrmXcharFlag) invocation.data.extractChrStart = invocation.data.extractChrEnd = (invocation.data.autosomeNum + 1);
}

bool runRawFileConversion(LegacyInvocation& invocation) {
    if (invocation.general.rawFilenameFile.empty()) return false;
    if (invocation.general.rawSummaryFile.empty()) LOGGER.e(0, "please input the summary information for the raw data files by the option --raw-summary.");
    RawIllumina::convert(invocation.general.rawSummaryFile, invocation.general.rawFilenameFile, invocation.general.gcCutoff, invocation.data.out);
    return true;
}

bool runHapmapGeneticDistance(const LegacyInvocation& invocation) {
    if (!invocation.data.bfileFlag || !invocation.simulation.hapmapGenetDst) return false;
    std::vector<GeneticDistance::Marker> markers = GeneticDistance::readPlinkBim(invocation.data.bfile + ".bim");
    GeneticDistance::writeHapMap(invocation.simulation.hapmapGenetDstFile, invocation.data.autosomeNum, markers, invocation.data.out);
    return true;
}

bool runGrmTerminalPath(const LegacyInvocation& invocation) {
    const bool grm_terminal = !invocation.data.bfileFlag &&
                              !(invocation.data.doseBeagleFlag || invocation.data.doseMachFlag || invocation.data.doseMachGzFlag) &&
                              !invocation.reml.heRegFlag && !invocation.reml.heRegBivarFlag && !invocation.reml.remlFlag && !invocation.reml.bivarRemlFlag &&
                              (invocation.grm.grmFlag || invocation.grm.mGrmFlag);

    const bool pure_grm_pca = grm_terminal && invocation.grm.pcaFlag && invocation.grm.grmFlag && !invocation.grm.mGrmFlag &&
                              invocation.data.keepIndiFile.empty() && invocation.data.removeIndiFile.empty() && !(invocation.grm.grmCutoff > -1.0);
    if (pure_grm_pca) {
        GRMMerge::Samples samples;
        GRMMerge::readIds(invocation.grm.grmFile, true, samples);
        DenseGRM::MatrixData matrix_data = DenseGRM::read(
            invocation.grm.grmFile, static_cast<int>(samples.keep.size()),
            invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag, true, false);
        matrix_data.counts.resize(0, 0);
        PCA::write(matrix_data.matrix, samples.familyIds, samples.individualIds,
                   samples.keep, invocation.data.out, invocation.grm.outPcNum);
        return true;
    }

    const bool pure_grm_merge = grm_terminal && !invocation.grm.pcaFlag && invocation.grm.makeGrmFlag && invocation.grm.mGrmFlag &&
                                invocation.data.keepIndiFile.empty() && invocation.data.removeIndiFile.empty() && invocation.data.updateSexFile.empty() &&
                                !(invocation.grm.grmCutoff > -1.0) && !(invocation.grm.grmAdjFac > -1.0) && !(invocation.grm.dosageCompen > -1);
    if (pure_grm_merge) {
        GRMMerge::merge(invocation.grm.grmFile, invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag, invocation.data.out, invocation.grm.grmOutBinFlag);
        return true;
    }

    const bool pure_single_grm = grm_terminal && invocation.grm.grmFlag && !invocation.grm.mGrmFlag && !invocation.grm.pcaFlag &&
                                 invocation.grm.makeGrmFlag && !invocation.grm.alignGrmFlag && !(invocation.grm.bKThreshold > -1) &&
                                 invocation.data.keepIndiFile.empty() && invocation.data.removeIndiFile.empty() && invocation.data.updateSexFile.empty() &&
                                 !(invocation.grm.grmCutoff > -1.0) && !(invocation.grm.grmAdjFac > -1.0) && !(invocation.grm.dosageCompen > -1);
    if (pure_single_grm) {
        GRMConversion::convert(invocation.grm.grmFile, invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag, invocation.data.out, invocation.grm.grmOutBinFlag);
        return true;
    }

    const bool pure_grm_bk = grm_terminal && invocation.grm.grmFlag && !invocation.grm.mGrmFlag && !invocation.grm.pcaFlag &&
                             !invocation.grm.makeGrmFlag && !invocation.grm.alignGrmFlag && invocation.grm.bKThreshold > -1 &&
                             invocation.data.keepIndiFile.empty() && invocation.data.removeIndiFile.empty();
    if (pure_grm_bk) {
        GRMMerge::Samples samples;
        const GRMMerge::IdFile ids = GRMMerge::readIds(invocation.grm.grmFile, true, samples);
        DenseGRM::MatrixData matrix_data = DenseGRM::read(
            invocation.grm.grmFile, static_cast<int>(ids.ids.size()),
            invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag, false, false);
        GRMPruning::apply(matrix_data.matrix, matrix_data.counts, samples.keep, invocation.grm.bKThreshold, false);
        const DenseGRM::Output output{matrix_data.matrix, matrix_data.counts,
                                      samples.familyIds, samples.individualIds, samples.keep};
        DenseGRM::write(output, invocation.data.out, invocation.grm.grmOutBinFlag);
        return true;
    }

    if (grm_terminal && !invocation.grm.pcaFlag && !invocation.grm.makeGrmFlag && invocation.grm.alignGrmFlag) {
        GRMAlignment::align(invocation.grm.grmFile, invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag);
        return true;
    }
    return false;
}

LDWorkflow::Options ldOptions(const LegacyInvocation& invocation) {
    LDWorkflow::Options options;
    options.step = invocation.ld.ldStep;
    options.windowSize = invocation.ld.ldWind;
    options.alpha = invocation.ld.ldSig;
    options.includeQ = invocation.ld.ldI;
    options.saveRam = invocation.data.saveRam;
    options.rsqCutoff = invocation.ld.ldRsqCutoff;
    options.dominance = invocation.grm.dominanceFlag;
    options.multiSetFile = invocation.ld.ldScoreMultiFile;
    options.regionFile = invocation.ld.ldFile;
    options.segmentSize = invocation.ld.ldSeg;
    options.pruningCutoff = invocation.ld.ldPruneRsq;
    options.adjustLdScore = invocation.ld.ldscoreAdjFlag;
    return options;
}

void runLd(const LegacyInvocation& invocation, GenotypeData& genotype_data, LDWorkflow::Operation operation) {
    LDWorkflow::Options options = ldOptions(invocation);
    options.operation = operation;
    LDWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

PopulationWorkflow::Options populationOptions(const LegacyInvocation& invocation, PopulationWorkflow::Operation operation) {
    PopulationWorkflow::Options options;
    options.operation = operation;
    options.ancestralAlleleFile = invocation.population.paaFile;
    options.includeAll = invocation.grm.ibcAll;
    options.subpopulationFile = invocation.population.subpopuFile;
    return options;
}

void runPopulation(const LegacyInvocation& invocation, GenotypeData& genotype_data, PopulationWorkflow::Operation operation) {
    PopulationWorkflow workflow(std::move(genotype_data), populationOptions(invocation, operation));
    workflow.run();
}

GRMConstructionWorkflow::Options grmConstructionOptions(const LegacyInvocation& invocation) {
    GRMConstructionWorkflow::Options options;
    options.dominance = invocation.grm.dominanceFlag;
    options.xchr = invocation.grm.makeGrmXcharFlag;
    options.inbred = invocation.grm.makeGrmInbredFlag;
    options.outputBinary = invocation.grm.grmOutBinFlag;
    options.method = invocation.grm.makeGrmMtd;
    options.associationOnly = false;
    options.diagonalF3 = invocation.grm.makeGrmF3Flag;
    options.subpopulationFile = invocation.population.subpopuFile;
    return options;
}

void runGrmConstruction(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    GRMConstructionWorkflow workflow(std::move(genotype_data), grmConstructionOptions(invocation));
    workflow.run();
}

PCProjectWorkflow::Options pcProjectOptions(const LegacyInvocation& invocation, PCProjectWorkflow::Operation operation) {
    PCProjectWorkflow::Options options;
    options.operation = operation;
    options.pcFile = invocation.population.pcFile;
    options.projectFile = invocation.population.projectFile;
    options.projectN = invocation.population.projectN;
    return options;
}

void runPcProject(const LegacyInvocation& invocation, GenotypeData& genotype_data, PCProjectWorkflow::Operation operation) {
    PCProjectWorkflow workflow(std::move(genotype_data), pcProjectOptions(invocation, operation));
    workflow.run();
}

void runSnpBlup(GenotypeData& genotype_data, SNPBLUPWorkflow::Operation operation) {
    SNPBLUPWorkflow::Options options;
    options.operation = operation;
    SNPBLUPWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

COJOWorkflow::Options cojoOptions(const LegacyInvocation& invocation) {
    COJOWorkflow::Options options;
    options.summaryFile = invocation.cojo.massocFile;
    options.windowSize = invocation.cojo.massocWind;
    options.collinearity = invocation.cojo.massocCollinear;
    options.genomicControl = invocation.cojo.massocGcFlag;
    options.genomicControlValue = invocation.cojo.massocGcVal;
    options.actualGenotypes = invocation.cojo.massocActualGenoFlag;
    options.frequencyThreshold = freq_thresh;
    return options;
}

void runCojo(GenotypeData& genotype_data, COJOWorkflow::Options options) {
    COJOWorkflow workflow(std::move(genotype_data), std::move(options));
    workflow.run();
}

void runSbat(const LegacyInvocation& invocation, GenotypeData& genotype_data, SBATWorkflow::Operation operation) {
    SBATWorkflow::Options options;
    options.operation = operation;
    options.summaryFile = invocation.bat.sbatSAssocFile;
    options.geneAnnotationFile = invocation.bat.sbatGAnnoFile;
    options.snpsetFile = invocation.bat.sbatSnpsetFile;
    options.windowSize = invocation.bat.sbatWind;
    options.segmentSize = invocation.bat.sbatSegSize;
    options.ldCutoff = invocation.bat.sbatLdCutoff;
    options.writeSnpset = invocation.bat.sbatWriteSnpset;
    options.genomicControl = invocation.cojo.massocGcFlag;
    options.genomicControlValue = invocation.cojo.massocGcVal;
    options.frequencyThreshold = freq_thresh;
    SBATWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

void runMbat(const LegacyInvocation& invocation, GenotypeData& genotype_data, MBATWorkflow::Operation operation) {
    MBATWorkflow::Options options;
    options.operation = operation;
    options.summaryFile = invocation.bat.mbatSAssocFile;
    options.geneAnnotationFile = invocation.bat.mbatGAnnoFile;
    options.snpsetFile = invocation.bat.mbatSnpsetFile;
    options.windowSize = invocation.bat.mbatWind;
    options.svdGamma = invocation.bat.mbatSvdGamma;
    options.ldCutoff = invocation.bat.sbatLdCutoff;
    options.writeSnpset = invocation.bat.mbatWriteSnpset;
    options.printAllP = invocation.bat.mbatPrintAllP;
    options.genomicControl = invocation.cojo.massocGcFlag;
    options.genomicControlValue = invocation.cojo.massocGcVal;
    options.frequencyThreshold = freq_thresh;
    MBATWorkflow workflow(std::move(genotype_data), options);
    workflow.run();
}

GWASSimulationWorkflow::Options simulationOptions(const LegacyInvocation& invocation) {
    GWASSimulationWorkflow::Options options;
    options.replicates = invocation.simulation.simuRep;
    options.qtlFile = invocation.simulation.simuCausal;
    options.caseCount = invocation.simulation.simuCaseNum;
    options.controlCount = invocation.simulation.simuControlNum;
    options.heritability = invocation.simulation.simuH2;
    options.prevalence = invocation.simulation.simuK;
    options.seed = invocation.simulation.simuSeed;
    options.outputCausal = invocation.simulation.simuOutputCausal;
    options.emBayesB = invocation.simulation.simuEmbFlag;
    options.effectModel = invocation.simulation.simuEffMod;
    return options;
}

void runSimulation(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    GWASSimulationWorkflow workflow(std::move(genotype_data), simulationOptions(invocation));
    workflow.run();
}

MLMAWorkflow::Options mlmaOptions(const LegacyInvocation& invocation) {
    MLMAWorkflow::Options options;
    options.grmFile = invocation.grm.grmFile;
    options.multiGrm = invocation.grm.mGrmFlag;
    options.subtractGrmFile = invocation.mlma.subtractGrmFile;
    options.inputBinary = invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag;
    options.phenotypeFile = invocation.reml.phenFile;
    options.quantitativeCovariateFile = invocation.reml.qcovarFile;
    options.covariateFile = invocation.reml.covarFile;
    options.selectedTrait = invocation.reml.mphen;
    options.maxIterations = invocation.reml.maxIter;
    options.priorProportions = invocation.reml.remlPriors;
    options.priorVariances = invocation.reml.remlPriorsVar;
    options.noConstraint = invocation.reml.noConstrain;
    options.withinFamily = invocation.reml.withinFamily;
    options.inbred = invocation.grm.makeGrmInbredFlag;
    options.noAdjustCovariates = invocation.mlma.mlmaNoAdjCovar;
    options.remlMethod = invocation.reml.remlMtd;
    options.inversion.method = invocation.reml.remlInvMethod;
    options.inversion.diagonalAdjustment = invocation.reml.remlDiagVAdj;
    options.inversion.diagonalMultiplier = invocation.reml.remlDiagMul;
    options.fixedVariance = invocation.reml.remlFixedVarFlag;
    options.forceConverge = invocation.reml.remlForceConvergeFlag;
    options.noConverge = invocation.reml.remlNoConvergeFlag;
    options.allowConstrainedRun = invocation.reml.remlAllowConstrainRun;
    return options;
}

void runMlma(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    MLMAWorkflow workflow(std::move(genotype_data), mlmaOptions(invocation));
    workflow.run();
}

void runMlmaLoco(const LegacyInvocation& invocation, GenotypeData& genotype_data) {
    MLMAWorkflow workflow(std::move(genotype_data), mlmaOptions(invocation));
    workflow.runLoco();
}

void runBfileInvocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.data.bfile2Flag) {
        LOGGER << "There are two datasets specified (in PLINK binary PED format).\nReading dataset 1 ..." << std::endl;
        if (invocation.data.updateFreqFile.empty()) LOGGER.e(0, "since there are two datasets, you should update the allele frequencies calculated from the combined dataset.");
    }
    // Read the list, if there are multiple bfiles
    if (invocation.data.bfileFlag == 2) invocation.data.multiBfiles = genotype_data.read_bfile_list(invocation.data.bfileList);
    // Start to read the genotypes
    if (invocation.data.bfileFlag == 1) genotype_data.read_famfile(invocation.data.bfile + ".fam");
    else genotype_data.read_multi_famfiles(invocation.data.multiBfiles);
    if (!invocation.data.keepIndiFile.empty()) genotype_data.keep_indi(invocation.data.keepIndiFile);
    if (!invocation.data.removeIndiFile.empty()) genotype_data.remove_indi(invocation.data.removeIndiFile);
    if (!invocation.data.updateSexFile.empty()) genotype_data.update_sex(invocation.data.updateSexFile);
    if (!invocation.reml.blupIndiFile.empty()) genotype_data.read_indi_blup(invocation.reml.blupIndiFile);
    if (invocation.data.bfileFlag == 1) genotype_data.read_bimfile(invocation.data.bfile + ".bim");
    else genotype_data.read_multi_bimfiles(invocation.data.multiBfiles);
    if (!invocation.data.extractSnpFile.empty()) genotype_data.extract_snp(invocation.data.extractSnpFile);
    if (invocation.data.extractChrStart > 0) genotype_data.extract_chr(invocation.data.extractChrStart, invocation.data.extractChrEnd);
    if (invocation.data.extractRegionChr > 0) genotype_data.extract_region_bp(invocation.data.extractRegionChr, invocation.data.extractRegionBp, invocation.data.extractRegionWind);
    if (!invocation.data.extractSnpName.empty()) {
        if (invocation.data.extractRegionWind > 0) genotype_data.extract_region_snp(invocation.data.extractSnpName, invocation.data.extractRegionWind);
        else genotype_data.extract_single_snp(invocation.data.extractSnpName);
    }
    if (!invocation.data.excludeSnpFile.empty()) genotype_data.exclude_snp(invocation.data.excludeSnpFile);
    if (invocation.data.excludeRegionChr > 0) genotype_data.exclude_region_bp(invocation.data.excludeRegionChr, invocation.data.excludeRegionBp, invocation.data.extractRegionWind);
    if (!invocation.data.excludeSnpName.empty()) {
        if (invocation.data.extractRegionWind > 0) genotype_data.exclude_region_snp(invocation.data.excludeSnpName, invocation.data.extractRegionWind);
        else genotype_data.exclude_single_snp(invocation.data.excludeSnpName);
    }
    if (!invocation.data.updateRefAFile.empty()) genotype_data.update_ref_A(invocation.data.updateRefAFile);
    if (invocation.ld.ld) genotype_data.read_LD_target_SNPs(invocation.ld.ldFile);
    if (invocation.data.bfileFlag == 1) genotype_data.read_bedfile(invocation.data.bfile + ".bed");
    else genotype_data.read_multi_bedfiles(invocation.data.multiBfiles);

    if (!invocation.data.updateImpRsqFile.empty()) genotype_data.update_impRsq(invocation.data.updateImpRsqFile);
    if (!invocation.data.updateFreqFile.empty()) genotype_data.update_freq(invocation.data.updateFreqFile);
    if (invocation.data.doseRsqCutoff > 0.0) genotype_data.filter_impRsq(invocation.data.doseRsqCutoff);
    if (invocation.data.maf > 0) genotype_data.filter_snp_maf(invocation.data.maf);
    if (invocation.data.maxMaf > 0.0) genotype_data.filter_snp_max_maf(invocation.data.maxMaf);
    if (invocation.data.outFreqFlag) genotype_data.save_freq(invocation.data.outSsqFlag);
    else if (!invocation.population.paaFile.empty()) runPopulation(invocation, genotype_data, PopulationWorkflow::Operation::Paa);
    else if (invocation.grm.ibc) runPopulation(invocation, genotype_data, PopulationWorkflow::Operation::Ibc);
    else if (invocation.grm.makeGrmFlag) runGrmConstruction(invocation, genotype_data);
    else if (invocation.data.recode || invocation.data.recodeNomiss || invocation.data.recodeStd) genotype_data.save_XMat(invocation.data.recodeNomiss, invocation.data.recodeStd);
    else if (invocation.ld.ld) runLd(invocation, genotype_data, LDWorkflow::Operation::Blocks);
    else if (invocation.ld.ldPruneRsq > -1.0) runLd(invocation, genotype_data, LDWorkflow::Operation::Prune);
    else if (invocation.ld.ldScoreFlag) {
        if (invocation.ld.ldScoreMultiFile.empty()) runLd(invocation, genotype_data, LDWorkflow::Operation::MeanRsq);
        else runLd(invocation, genotype_data, LDWorkflow::Operation::MultiSet);
    } else if (invocation.ld.ldMeanRsqSegFlag) runLd(invocation, genotype_data, LDWorkflow::Operation::Region);
    else if (invocation.ld.ldMaxRsqFlag) runLd(invocation, genotype_data, LDWorkflow::Operation::MaxRsq);
    else if (invocation.reml.blupSnpFlag) runSnpBlup(genotype_data, SNPBLUPWorkflow::Operation::HardCalls);
    else if (invocation.mlma.mlmaFlag) runMlma(invocation, genotype_data);
    else if (invocation.mlma.mlmaLocoFlag) runMlmaLoco(invocation, genotype_data);
    else if (invocation.cojo.massocSlctFlag | invocation.cojo.massocJointFlag) {
        COJOWorkflow::Options options = cojoOptions(invocation);
        options.operation = COJOWorkflow::Operation::Select;
        options.pCutoff = invocation.cojo.massocP;
        options.topSnps = invocation.cojo.massocTopSNPs;
        options.jointOnly = invocation.cojo.massocJointFlag;
        options.selectionAlgorithm = invocation.cojo.massocMldSlctAlg;
        options.conditionalOutputThreshold = invocation.cojo.massocOutPThresh;
        runCojo(genotype_data, options);
    } else if (!invocation.cojo.massocCondSnplist.empty()) {
        COJOWorkflow::Options options = cojoOptions(invocation);
        options.operation = COJOWorkflow::Operation::Conditional;
        options.givenSnplistFile = invocation.cojo.massocCondSnplist;
        options.conditionalOutputThreshold = invocation.cojo.massocOutPThresh;
        runCojo(genotype_data, options);
    } else if (invocation.cojo.massocSblupFlag) {
        COJOWorkflow::Options options = cojoOptions(invocation);
        options.operation = COJOWorkflow::Operation::Sblup;
        options.sblupLambda = invocation.cojo.massocSblupFac;
        runCojo(genotype_data, options);
    }

    else if (invocation.simulation.simuQtFlag || invocation.simulation.simuCc) runSimulation(invocation, genotype_data);
    else if (invocation.data.makeBedFlag) genotype_data.save_plink();
    else if (invocation.population.fstFlag) runPopulation(invocation, genotype_data, PopulationWorkflow::Operation::Fst);
    else if (!invocation.bat.sbatSAssocFile.empty()) {
        if (!invocation.bat.sbatGAnnoFile.empty()) runSbat(invocation, genotype_data, SBATWorkflow::Operation::Gene);
        else if (!invocation.bat.sbatSnpsetFile.empty()) runSbat(invocation, genotype_data, SBATWorkflow::Operation::Set);
        else if (invocation.bat.sbatSegFlag) runSbat(invocation, genotype_data, SBATWorkflow::Operation::Segment);
    } else if (!invocation.bat.mbatSAssocFile.empty()) {
        if (!invocation.bat.mbatGAnnoFile.empty()) runMbat(invocation, genotype_data, MBATWorkflow::Operation::Gene);
        else if (!invocation.bat.mbatSnpsetFile.empty()) runMbat(invocation, genotype_data, MBATWorkflow::Operation::Set);
    } else if (invocation.population.gwasAdjPcFlag) {
        invocation.population.pclFlag = false;
        PCAdjustWorkflow::Options options;
        options.listFile = invocation.population.pcadjustListFile;
        options.pcFile = invocation.population.pcFile;
        options.frequencyThreshold = freq_thresh;
        options.windowSize = invocation.population.pcAdjWindSize;
        PCAdjustWorkflow workflow(std::move(genotype_data), options);
        workflow.run();
    } else if (invocation.population.pclFlag) runPcProject(invocation, genotype_data, PCProjectWorkflow::Operation::PcLoading);
    else if (invocation.population.projectFlag) runPcProject(invocation, genotype_data, PCProjectWorkflow::Operation::Project);
}

void runDosageInvocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.cojo.massocSlctFlag | invocation.cojo.massocJointFlag | !invocation.cojo.massocCondSnplist.empty()) LOGGER.e(0, "the --dosage option can't be used in combination with the --cojo options.");
    if (invocation.data.doseMachFlag) genotype_data.read_imp_info_mach(invocation.data.doseInfoFile);
    else if (invocation.data.doseMachGzFlag) genotype_data.read_imp_info_mach_gz(invocation.data.doseInfoFile);
    else if (invocation.data.doseBeagleFlag) genotype_data.read_imp_info_beagle(invocation.data.doseInfoFile);
    if (!invocation.data.extractSnpFile.empty()) genotype_data.extract_snp(invocation.data.extractSnpFile);
    if (!invocation.data.excludeSnpFile.empty()) genotype_data.exclude_snp(invocation.data.excludeSnpFile);
    if (!invocation.data.extractSnpName.empty()) genotype_data.extract_single_snp(invocation.data.extractSnpName);
    if (!invocation.data.excludeSnpName.empty()) genotype_data.exclude_single_snp(invocation.data.excludeSnpName);
    if (invocation.data.extractChrStart > 0) LOGGER << "Warning: the option --chr, --autosome or --nonautosome is inactive for dosage data." << std::endl;
    if (!invocation.data.updateRefAFile.empty()) genotype_data.update_ref_A(invocation.data.updateRefAFile);
    if (invocation.data.doseMachFlag) genotype_data.read_imp_dose_mach(invocation.data.doseFile, invocation.data.keepIndiFile, invocation.data.removeIndiFile, invocation.reml.blupIndiFile);
    else if (invocation.data.doseMachGzFlag) genotype_data.read_imp_dose_mach_gz(invocation.data.doseFile, invocation.data.keepIndiFile, invocation.data.removeIndiFile, invocation.reml.blupIndiFile);
    else if (invocation.data.doseBeagleFlag) genotype_data.read_imp_dose_beagle(invocation.data.doseFile, invocation.data.keepIndiFile, invocation.data.removeIndiFile, invocation.reml.blupIndiFile);
    if (!invocation.data.updateSexFile.empty()) genotype_data.update_sex(invocation.data.updateSexFile);
    if (!invocation.data.updateImpRsqFile.empty()) genotype_data.update_impRsq(invocation.data.updateImpRsqFile);
    if (!invocation.data.updateFreqFile.empty()) genotype_data.update_freq(invocation.data.updateFreqFile);
    if (invocation.data.doseRsqCutoff > 0.0) genotype_data.filter_impRsq(invocation.data.doseRsqCutoff);
    if (invocation.data.maf > 0.0) genotype_data.filter_snp_maf(invocation.data.maf);
    if (invocation.data.maxMaf > 0.0) genotype_data.filter_snp_max_maf(invocation.data.maxMaf);
    if (invocation.data.outFreqFlag) genotype_data.save_freq(invocation.data.outSsqFlag);
    else if (invocation.grm.makeGrmFlag) runGrmConstruction(invocation, genotype_data);
    else if (invocation.data.recode || invocation.data.recodeNomiss || invocation.data.recodeStd) genotype_data.save_XMat(invocation.data.recodeNomiss, invocation.data.recodeStd);
    else if (invocation.ld.ldPruneRsq > -1.0) runLd(invocation, genotype_data, LDWorkflow::Operation::Prune);
    else if (invocation.ld.ldScoreFlag) {
        if (invocation.ld.ldScoreMultiFile.empty()) runLd(invocation, genotype_data, LDWorkflow::Operation::MeanRsq);
        else runLd(invocation, genotype_data, LDWorkflow::Operation::MultiSet);
    } else if (invocation.ld.ldMaxRsqFlag) runLd(invocation, genotype_data, LDWorkflow::Operation::MaxRsq);
    else if (invocation.reml.blupSnpFlag) runSnpBlup(genotype_data, SNPBLUPWorkflow::Operation::Dosage);
    else if (invocation.cojo.massocSblupFlag) {
        COJOWorkflow::Options options = cojoOptions(invocation);
        options.operation = COJOWorkflow::Operation::Sblup;
        options.sblupLambda = invocation.cojo.massocSblupFac;
        runCojo(genotype_data, options);
    } else if (invocation.simulation.simuQtFlag || invocation.simulation.simuCc) runSimulation(invocation, genotype_data);
    else if (invocation.data.makeBedFlag) genotype_data.save_plink();
    else if (invocation.population.fstFlag) runPopulation(invocation, genotype_data, PopulationWorkflow::Operation::Fst);
    else if (invocation.mlma.mlmaFlag) runMlma(invocation, genotype_data);
    else if (invocation.mlma.mlmaLocoFlag) runMlmaLoco(invocation, genotype_data);
}

void runHeRemlInvocation(const LegacyInvocation& invocation) {
    if (invocation.reml.heRegFlag) {
        HEAnalysis::Options options;
        options.grmFile = invocation.grm.grmFile;
        options.multiGrm = invocation.grm.mGrmFlag;
        options.phenotypeFile = invocation.reml.phenFile;
        options.keepFile = invocation.data.keepIndiFile;
        options.removeFile = invocation.data.removeIndiFile;
        options.selectedTrait = invocation.reml.mphen;
        options.outputPrefix = invocation.data.out;
        HEAnalysis::runUnivariate(options);
    } else if (invocation.reml.heRegBivarFlag) {
        HEAnalysis::Options options;
        options.grmFile = invocation.grm.grmFile;
        options.multiGrm = invocation.grm.mGrmFlag;
        options.phenotypeFile = invocation.reml.phenFile;
        options.keepFile = invocation.data.keepIndiFile;
        options.removeFile = invocation.data.removeIndiFile;
        options.selectedTrait = invocation.reml.mphen;
        options.secondTrait = invocation.reml.mphen2;
        options.outputPrefix = invocation.data.out;
        HEAnalysis::runBivariate(options);
    } else if ((invocation.reml.remlFlag || invocation.reml.bivarRemlFlag) && invocation.reml.phenFile.empty()) LOGGER.e(0, "\n a phenotype file is required for reml analysis.\n");
    else if (invocation.reml.bivarRemlFlag) {
        BivariateREMLWorkflow::Options options;
        options.grmFile = invocation.grm.grmFile;
        options.multiGrm = invocation.grm.mGrmFlag;
        options.inputBinary = invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag;
        options.phenotypeFile = invocation.reml.phenFile;
        options.selectedTrait = invocation.reml.mphen;
        options.secondTrait = invocation.reml.mphen2;
        options.quantitativeCovariateFile = invocation.reml.qcovarFile;
        options.covariateFile = invocation.reml.covarFile;
        options.keepFile = invocation.data.keepIndiFile;
        options.removeFile = invocation.data.removeIndiFile;
        options.sexFile = invocation.data.updateSexFile;
        options.cutoff = invocation.grm.grmCutoff;
        options.adjustmentFactor = invocation.grm.grmAdjFac;
        options.dosageCompensation = invocation.grm.dosageCompen;
        options.predictRandomEffects = invocation.reml.predRandEff;
        options.estimateFixedEffects = invocation.reml.estFixEff;
        options.estimateFixedEffectVariance = invocation.reml.estFixEffVar;
        options.remlMethod = invocation.reml.remlMtd;
        options.maxIterations = invocation.reml.maxIter;
        options.inversion.method = invocation.reml.remlInvMethod;
        options.inversion.diagonalAdjustment = invocation.reml.remlDiagVAdj;
        options.inversion.diagonalMultiplier = invocation.reml.remlDiagMul;
        options.priorProportions = invocation.reml.remlPriors;
        options.priorVariances = invocation.reml.remlPriorsVar;
        options.prevalence = invocation.reml.prevalence;
        options.secondPrevalence = invocation.reml.prevalence2;
        options.noConstraint = invocation.reml.noConstrain;
        options.ignoreResidualCovariance = invocation.reml.ignoreCe;
        options.fixedCorrelationValues = invocation.reml.fixedRgVal;
        options.noCorrelationConstraint = invocation.reml.bivarNoConstrain;
        options.fixedVariance = invocation.reml.remlFixedVarFlag;
        options.forceConverge = invocation.reml.remlForceConvergeFlag;
        options.noConverge = invocation.reml.remlNoConvergeFlag;
        options.allowConstrainedRun = invocation.reml.remlAllowConstrainRun;
        options.crossValidation = invocation.reml.cvBlup;
        options.outputPrefix = invocation.data.out;
        BivariateREMLWorkflow::run(options);
    } else if (invocation.reml.remlFlag) {
        UnivariateREMLWorkflow::Options options;
        options.grmFile = invocation.grm.grmFile;
        options.multiGrm = invocation.grm.mGrmFlag;
        options.inputBinary = invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag;
        options.phenotypeFile = invocation.reml.phenFile;
        options.selectedTrait = invocation.reml.mphen;
        options.quantitativeCovariateFile = invocation.reml.qcovarFile;
        options.covariateFile = invocation.reml.covarFile;
        options.quantitativeEnvironmentFile = invocation.reml.qgxeFile;
        options.environmentFile = invocation.reml.gxeFile;
        options.keepFile = invocation.data.keepIndiFile;
        options.removeFile = invocation.data.removeIndiFile;
        options.sexFile = invocation.data.updateSexFile;
        options.weightFile = invocation.reml.weightFile;
        options.cutoff = invocation.grm.grmCutoff;
        options.adjustmentFactor = invocation.grm.grmAdjFac;
        options.dosageCompensation = invocation.grm.dosageCompen;
        options.predictRandomEffects = invocation.reml.predRandEff;
        options.estimateFixedEffects = invocation.reml.estFixEff;
        options.estimateFixedEffectVariance = invocation.reml.estFixEffVar;
        options.remlMethod = invocation.reml.remlMtd;
        options.maxIterations = invocation.reml.maxIter;
        options.inversion.method = invocation.reml.remlInvMethod;
        options.inversion.diagonalAdjustment = invocation.reml.remlDiagVAdj;
        options.inversion.diagonalMultiplier = invocation.reml.remlDiagMul;
        options.priorProportions = invocation.reml.remlPriors;
        options.priorVariances = invocation.reml.remlPriorsVar;
        options.reducedComponentDrop = invocation.reml.remlDrop;
        options.noLikelihoodRatioTest = invocation.reml.noLrt;
        options.prevalence = invocation.reml.prevalence;
        options.noConstraint = invocation.reml.noConstrain;
        options.associationOnly = invocation.mlma.mlmaFlag;
        options.withinFamily = invocation.reml.withinFamily;
        options.bending = invocation.reml.remlBending;
        options.unitDiagonal = invocation.reml.remlDiagOne;
        options.fixedVariance = invocation.reml.remlFixedVarFlag;
        options.forceConverge = invocation.reml.remlForceConvergeFlag;
        options.noConverge = invocation.reml.remlNoConvergeFlag;
        options.allowConstrainedRun = invocation.reml.remlAllowConstrainRun;
        options.crossValidation = invocation.reml.cvBlup;
        options.outputPrefix = invocation.data.out;
        UnivariateREMLWorkflow::run(options);
    }
}

void runGrmWorkflowInvocation(LegacyInvocation& invocation, GenotypeData& genotype_data) {
    if (invocation.grm.grmFlag || invocation.grm.mGrmFlag) {
        if (invocation.grm.pcaFlag || invocation.grm.makeGrmFlag || invocation.grm.bKThreshold > -1) {
            GRMWorkflow::Options grm_options;
            grm_options.grmFile = invocation.grm.grmFile;
            grm_options.multiGrm = invocation.grm.mGrmFlag;
            grm_options.keepFile = invocation.data.keepIndiFile;
            grm_options.removeFile = invocation.data.removeIndiFile;
            grm_options.inputBinary = invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag;
            grm_options.outputBinary = invocation.grm.grmOutBinFlag;
            grm_options.outputPrefix = invocation.data.out;
            if (invocation.grm.pcaFlag) {
                grm_options.operation = GRMWorkflow::Operation::PCA;
                grm_options.cutoff = invocation.grm.grmCutoff;
                grm_options.pcCount = invocation.grm.outPcNum;
            } else if (invocation.grm.makeGrmFlag) {
                grm_options.sexFile = invocation.data.updateSexFile;
                grm_options.cutoff = invocation.grm.grmCutoff;
                grm_options.adjustmentFactor = invocation.grm.grmAdjFac;
                grm_options.dosageCompensation = invocation.grm.dosageCompen;
            } else {
                grm_options.operation = GRMWorkflow::Operation::PruneBigK;
                grm_options.bigKThreshold = invocation.grm.bKThreshold;
            }
            GRMWorkflow::run(grm_options);
        }
    } else if (invocation.ld.ldMeanRsqSegFlag) {
        runLd(invocation, genotype_data, LDWorkflow::Operation::Region);
    } else {
        LOGGER.e(0, "no analysis has been launched by the option(s).\n");
    }
}

void dispatchLegacyInvocation(LegacyInvocation& invocation) {
    // Implement
    LOGGER << std::endl;
    if (runRawFileConversion(invocation)) return;
    if (runHapmapGeneticDistance(invocation)) return;
    if (runGrmTerminalPath(invocation)) return;

    auto* pter_gcta = new GenotypeData(invocation.data.autosomeNum, invocation.grm.rmHighLdCutoff, invocation.data.out);
    if (invocation.grm.grmBinFlag || invocation.grm.mGrmBinFlag) pter_gcta->enable_grm_bin_flag();
    if (invocation.data.bfileFlag) {
        runBfileInvocation(invocation, *pter_gcta);
    } else if (invocation.data.doseBeagleFlag || invocation.data.doseMachFlag || invocation.data.doseMachGzFlag) {
        runDosageInvocation(invocation, *pter_gcta);
    } else if (invocation.reml.heRegFlag || invocation.reml.heRegBivarFlag || invocation.reml.remlFlag || invocation.reml.bivarRemlFlag) {
        runHeRemlInvocation(invocation);
    } else {
        runGrmWorkflowInvocation(invocation, *pter_gcta);
    }

    delete pter_gcta;
}

} // namespace

void option(int option_num, char* option_str[]) {
    LegacyInvocation invocation = parseLegacyInvocation(option_num, option_str);
    validateLegacyInvocation(invocation);
    dispatchLegacyInvocation(invocation);
}
