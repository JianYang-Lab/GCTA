#include "analysis/MLMAWorkflow.h"

#include "analysis/GRMAlignment.h"
#include "analysis/MLMA.h"
#include "analysis/MLMALOCO.h"
#include "analysis/REMLAnalysis.h"
#include "analysis/REMLComponentNames.h"
#include "analysis/REMLDesign.h"
#include "analysis/REMLEnvironment.h"
#include "analysis/REMLInput.h"
#include "analysis/REMLReport.h"
#include "analysis/REMLSampleLayout.h"
#include "analysis/WithinFamilyREML.h"

#include "data/GenotypeData.h"

#include "infra/Logger.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <cstddef>
#include <fstream>
#include <map>
#include <memory>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace {
using Scalar = eigenMatrix::Scalar;
}

MLMAWorkflow::MLMAWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), options_(std::move(options)) {
}

void MLMAWorkflow::run() {
    within_family_ = options_.withinFamily;
    grm_bin_flag_ = options_.inputBinary;

    const bool quantitativeCovariate = !options_.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !options_.covariateFile.empty();
    bool noAdjustCovariates = options_.noAdjustCovariates;
    if (!quantitativeCovariate && !discreteCovariate) noAdjustCovariates = false;

    bool grmFlag = !options_.grmFile.empty();
    if (options_.multiGrm) grmFlag = false;
    const bool subtractGrmFlag = !options_.subtractGrmFile.empty();
    if (subtractGrmFlag && options_.multiGrm) {
        LOGGER.e(0, "the --mlma-subtract-grm option cannot be used in combination with the --mgrm option.");
    }

    int quantitativeCovariateCount = 0;
    int discreteCovariateCount = 0;
    std::vector<std::string> phenotypeIds;
    std::vector<std::vector<std::string>> phenotypeValues;
    std::vector<std::string> quantitativeCovariateIds;
    std::vector<std::vector<std::string>> quantitativeCovariates;
    std::vector<std::string> discreteCovariateIds;
    std::vector<std::vector<std::string>> discreteCovariates;
    std::vector<std::string> grmIds;
    std::vector<std::string> grmFiles;

    if (options_.phenotypeFile.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options_.phenotypeFile, options_.selectedTrait);
    phenotypeIds = std::move(phenotypes.rows.ids);
    phenotypeValues = std::move(phenotypes.rows.values);
    if (id_map_.empty()) {
        fid_ = std::move(phenotypes.familyIds);
        pid_ = std::move(phenotypes.individualIds);
        indi_num_ = fid_.size();
        init_keep();
    }
    update_id_map_kp(phenotypeIds, id_map_, keep_);
    if (quantitativeCovariate) {
        REMLInput::Rows rows;
        quantitativeCovariateCount = REMLInput::readCovariates(
            options_.quantitativeCovariateFile, rows, true);
        quantitativeCovariateIds = std::move(rows.ids);
        quantitativeCovariates = std::move(rows.values);
        update_id_map_kp(quantitativeCovariateIds, id_map_, keep_);
    }
    if (discreteCovariate) {
        REMLInput::Rows rows;
        discreteCovariateCount = REMLInput::readCovariates(
            options_.covariateFile, rows, false);
        discreteCovariateIds = std::move(rows.ids);
        discreteCovariates = std::move(rows.values);
        update_id_map_kp(discreteCovariateIds, id_map_, keep_);
    }
    // The GRM reads below will overwrite keep_.
    if (keep_.size() < 1) {
        LOGGER.e(0, "no individual is in common among the input files.");
    }

    if (subtractGrmFlag) {
        grmFiles.push_back(options_.grmFile);
        grmFiles.push_back(options_.subtractGrmFile);
        for (std::size_t i = 0; i < grmFiles.size(); i++) {
            read_grm(grmFiles[i], grmIds, false, true, true);
            update_id_map_kp(grmIds, id_map_, keep_);
        }
    } else {
        if (grmFlag) {
            grmFiles.push_back(options_.grmFile);
            read_grm(options_.grmFile, grmIds, true, false, true);
            update_id_map_kp(grmIds, id_map_, keep_);
        } else if (options_.multiGrm) {
            read_grm_filenames(options_.grmFile, grmFiles, false);
            for (std::size_t i = 0; i < grmFiles.size(); i++) {
                read_grm(grmFiles[i], grmIds, false, true, true);
                update_id_map_kp(grmIds, id_map_, keep_);
            }
        } else {
            grmFiles.push_back("NA");
            make_grm_mkl(options_.inbred);
            for (std::size_t i = 0; i < keep_.size(); i++) {
                grmIds.push_back(fid_[keep_[i]] + ":" + pid_[keep_[i]]);
            }
        }
    }

    REMLSampleLayout::SampleMap sampleMap =
        REMLSampleLayout::makeSampleMap(fid_, pid_, keep_);
    std::vector<std::string> commonIds = std::move(sampleMap.ids);
    std::map<std::string, int> commonIdRows = std::move(sampleMap.idRows);
    const int sampleCount = static_cast<int>(keep_.size());
    if (sampleCount < 1) LOGGER.e(0, "no individual is in common in the input files.");
    LOGGER << sampleCount << " individuals are in common in these files." << std::endl;

    eigenVector phenotype = REMLSampleLayout::fillPhenotype<Scalar>(
        commonIdRows, sampleCount, phenotypeIds, phenotypeValues, options_.selectedTrait);

    std::vector<int> componentIndices;
    std::vector<eigenMatrix> components;
    std::vector<int> kp;
    if (subtractGrmFlag) {
        componentIndices = REMLEnvironment::componentIndices(1, 0, 0);
        components.resize(componentIndices.size());

        LOGGER << "\nReading the primary GRM from [" << grmFiles[1] << "] ..." << std::endl;
        read_grm(grmFiles[1], grmIds, true, false, false);
        match_legacy_ids(commonIds, grmIds, kp);
        MLMA::AlignedGrm<Scalar> aligned = MLMA::alignGrm<Scalar>(grm_, grm_N_, kp);
        components[0] = std::move(aligned.values);
        Eigen::MatrixXf baseCounts = std::move(aligned.counts);

        LOGGER << "\nReading the secondary GRM from [" << grmFiles[0] << "] ..." << std::endl;
        read_grm(grmFiles[0], grmIds, true, false, false);
        LOGGER << "\nSubtracting [" << grmFiles[1] << "] from [" << grmFiles[0] << "] ..." << std::endl;
        match_legacy_ids(commonIds, grmIds, kp);
        MLMA::subtractGrm<Scalar>(components[0], baseCounts, grm_, grm_N_, kp);
        grm_.resize(0, 0);
        grm_N_.resize(0, 0);
    } else {
        componentIndices = REMLEnvironment::componentIndices(
            static_cast<int>(grmFiles.size()), 0, 0);
        components.resize(componentIndices.size());
        if (grmFlag) {
            match_legacy_ids(commonIds, grmIds, kp);
            components[0] = GRMAlignment::copyMatrix<Scalar>(grm_, kp);
            grm_.resize(0, 0);
        } else if (options_.multiGrm) {
            LOGGER << "There are " << grmFiles.size()
                   << " GRM file names specified in the file [" << options_.grmFile << "]." << std::endl;
            for (std::size_t i = 0; i < grmFiles.size(); i++) {
                LOGGER << "Reading the GRM from the " << i + 1 << "th file ..." << std::endl;
                read_grm(grmFiles[i], grmIds, true, false, true);
                match_legacy_ids(commonIds, grmIds, kp);
                components[i] = GRMAlignment::alignMatrix<Scalar>(grm_, kp);
            }
        } else {
            match_legacy_ids(commonIds, grmIds, kp);
            components[0] = MLMA::copyFlatGrm<Scalar>(grm_mkl_, sampleCount, kp);
            delete[] grm_mkl_;
            grm_mkl_ = nullptr;
        }
    }
    components[componentIndices.size() - 1] = eigenMatrix::Identity(sampleCount, sampleCount);

    std::vector<eigenMatrix> environmentFactors;
    eigenMatrix quantitativeEnvironment;
    REMLDesign::Design<Scalar> design = REMLDesign::constructDesign<Scalar>(
        sampleCount, commonIdRows, quantitativeCovariate, quantitativeCovariateCount,
        quantitativeCovariateIds, quantitativeCovariates, discreteCovariate,
        discreteCovariateCount, discreteCovariateIds, discreteCovariates,
        environmentFactors, quantitativeEnvironment);
    eigenMatrix covariates = std::move(design.matrix);
    const int covariateCount = design.columnCount;

    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendUnivariate(
        variableNames, heritabilityNames, static_cast<int>(grmFiles.size()), 0, 0);

    REMLAnalysis::Components<Scalar> sparseComponents;
    if (options_.withinFamily) {
        WithinFamilyREML::sparsify<Scalar>(
            components, sparseComponents, componentIndices, sampleCount);
        components.clear();
    }

    LOGGER << "\nPerforming MLM association analyses"
           << (subtractGrmFlag ? "" : " (including the candidate SNP)") << " ..." << std::endl;

    double phenotypicVariance = 0.0;
    int method = options_.remlMethod;
    bool informationNotInvertible = false;
    int vInverseMethod = 0;
    REMLAnalysis::Components<Scalar> originalComponentsSparse;
    std::vector<std::vector<int>> componentLayout;
    std::vector<std::vector<int>> previousLayout;
    std::vector<double> fixedCorrelationValues;
    eigenVector fixedEffects;
    eigenMatrix inverseV;
    eigenMatrix projection;
    const std::vector<int> reducedComponentIndices;

    const REMLAnalysis::Input<Scalar> input{
        components, componentIndices, reducedComponentIndices, covariates, phenotype,
        variableNames, heritabilityNames, sampleCount, phenotypicVariance, 0.0,
        options_.priorProportions, options_.priorVariances, false, options_.withinFamily,
        false, false, options_.maxIterations, options_.fixedVariance,
        options_.forceConverge, options_.noConverge, options_.allowConstrainedRun,
        options_.inversion, inverseV, projection, method, informationNotInvertible,
        vInverseMethod, sparseComponents, originalComponentsSparse, componentLayout,
        previousLayout, fixedCorrelationValues, false, true, true, options_.noConstraint,
        true, true, false, fixedEffects, REMLReport::CaseControl{false, 0.0, -2.0},
        REMLReport::CaseControl{false, 0.0, -2.0}, fid_, pid_, keep_, out_};
    REMLAnalysis::Result<Scalar> result = REMLAnalysis::run(input);
    std::vector<double> variance(result.variance.size());
    for (int i = 0; i < static_cast<int>(result.variance.size()); i++) {
        variance[i] = result.variance[i];
    }
    projection.resize(0, 0);
    components.clear();

    std::vector<float> associationPhenotypes = MLMA::associationPhenotype<Scalar>(
        phenotype, covariates, fixedEffects, noAdjustCovariates);

    if (mu_.empty()) calcu_mu();
    const int markerCount = static_cast<int>(include_.size());
    MLMA::BlockReader readBlock = [this](int start, int count) {
        std::vector<int> indices(count);
        for (int k = start, l = 0; l < count; k++, l++) indices[l] = k;
        Eigen::MatrixXf block;
        make_XMat_subset(block, indices, false);
        return block;
    };

    eigenVector beta;
    eigenVector se;
    eigenVector pval;
    if (noAdjustCovariates) {
        MLMA::Inverse inverse = [](int size, float* matrix) {
            double logdet = 0.0;
            return MLMA::invertFlatLU(size, matrix, logdet);
        };
        MLMA::CovariateInput<Scalar> associationInput{
            associationPhenotypes.data(), inverseV, covariates, covariateCount, sampleCount, markerCount,
            readBlock, inverse};
        MLMA::Result<Scalar> association = MLMA::runWithCovariates<Scalar>(associationInput);
        beta = std::move(association.beta);
        se = std::move(association.se);
        pval = std::move(association.pval);
    } else {
        MLMA::Input<Scalar> associationInput{
            associationPhenotypes.data(), inverseV, sampleCount, markerCount, readBlock};
        MLMA::Result<Scalar> association = MLMA::run<Scalar>(associationInput);
        beta = std::move(association.beta);
        se = std::move(association.se);
        pval = std::move(association.pval);
    }
    delete[] geno_mkl_;
    geno_mkl_ = nullptr;

    const std::string filename = out_ + ".mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << markerCount << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    MLMA::writeAssociationHeader(ofile);
    for (int i = 0; i < markerCount; i++) {
        const int j = include_[i];
        MLMA::AssociationRecord record{chr_[j], snp_name_[j], bp_[j], ref_A_[j],
                                       other_A_[j], 0.5 * mu_[j], beta[i], se[i], pval[i]};
        MLMA::writeAssociationRow(ofile, record);
    }
    ofile.close();
}

void MLMAWorkflow::runLoco() {
    within_family_ = false;

    const bool quantitativeCovariate = !options_.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !options_.covariateFile.empty();
    bool noAdjustCovariates = options_.noAdjustCovariates;
    if (!quantitativeCovariate && !discreteCovariate) noAdjustCovariates = false;

    int quantitativeCovariateCount = 0;
    int discreteCovariateCount = 0;
    std::vector<std::string> phenotypeIds;
    std::vector<std::vector<std::string>> phenotypeValues;
    std::vector<std::string> quantitativeCovariateIds;
    std::vector<std::vector<std::string>> quantitativeCovariates;
    std::vector<std::string> discreteCovariateIds;
    std::vector<std::vector<std::string>> discreteCovariates;

    if (options_.phenotypeFile.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        options_.phenotypeFile, options_.selectedTrait);
    phenotypeIds = std::move(phenotypes.rows.ids);
    phenotypeValues = std::move(phenotypes.rows.values);
    if (id_map_.empty()) {
        fid_ = std::move(phenotypes.familyIds);
        pid_ = std::move(phenotypes.individualIds);
        indi_num_ = fid_.size();
        init_keep();
    }
    update_id_map_kp(phenotypeIds, id_map_, keep_);
    if (quantitativeCovariate) {
        REMLInput::Rows rows;
        quantitativeCovariateCount = REMLInput::readCovariates(
            options_.quantitativeCovariateFile, rows, true);
        quantitativeCovariateIds = std::move(rows.ids);
        quantitativeCovariates = std::move(rows.values);
        update_id_map_kp(quantitativeCovariateIds, id_map_, keep_);
    }
    if (discreteCovariate) {
        REMLInput::Rows rows;
        discreteCovariateCount = REMLInput::readCovariates(
            options_.covariateFile, rows, false);
        discreteCovariateIds = std::move(rows.ids);
        discreteCovariates = std::move(rows.values);
        update_id_map_kp(discreteCovariateIds, id_map_, keep_);
    }
    const int sampleCount = static_cast<int>(keep_.size());
    if (sampleCount < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sampleCount << " individuals are in common in these files." << std::endl;

    MLMA::LocoChromosomes locoChromosomes =
        MLMA::locoChromosomes(chr_, autosome_num_);
    if (locoChromosomes.unique.size() < 2) {
        LOGGER.e(0, "There is only one chromosome. The MLM leave-on-chromosome-out (LOCO) analysis requires at least two chromosomes.");
    }
    const std::vector<int> chromosomes = locoChromosomes.autosomes;
    const std::vector<int> originalInclude(include_);
    const std::map<std::string, int> originalSnpNameMap(snp_name_map_);
    LOGGER << std::endl;
    if (mu_.empty()) calcu_mu();
    LOGGER << "\nCalculating the genetic relationship matrix for each of the "
           << chromosomes.size() << " chromosomes ... " << std::endl;
    MLMALOCO::State state = MLMALOCO::build(chromosomes, [&](int chromosome) {
        LOGGER << "Chr " << chromosome << ":" << std::endl;
        extract_chr(chromosome, chromosome);
        make_grm_mkl(options_.inbred);

        std::vector<int> markers(include_);
        const unsigned long markerCount = static_cast<unsigned long>(include_.size());
        include_ = originalInclude;
        snp_name_map_ = originalSnpNameMap;
        MLMALOCO::Built built{std::move(markers), markerCount,
                              std::unique_ptr<float[]>(grm_mkl_),
                              std::unique_ptr<float[]>(geno_mkl_)};
        grm_mkl_ = nullptr;
        geno_mkl_ = nullptr;
        return built;
    });

    std::vector<std::string> grmIds;
    for (std::size_t i = 0; i < keep_.size(); i++) {
        grmIds.push_back(fid_[keep_[i]] + ":" + pid_[keep_[i]]);
    }
    REMLSampleLayout::SampleMap sampleMap =
        REMLSampleLayout::makeSampleMap(fid_, pid_, keep_);
    std::vector<std::string> commonIds = std::move(sampleMap.ids);
    std::map<std::string, int> commonIdRows = std::move(sampleMap.idRows);

    eigenVector phenotype = REMLSampleLayout::fillPhenotype<Scalar>(
        commonIdRows, sampleCount, phenotypeIds, phenotypeValues, options_.selectedTrait);

    std::vector<eigenMatrix> environmentFactors;
    eigenMatrix quantitativeEnvironment;
    REMLDesign::Design<Scalar> design = REMLDesign::constructDesign<Scalar>(
        sampleCount, commonIdRows, quantitativeCovariate, quantitativeCovariateCount,
        quantitativeCovariateIds, quantitativeCovariates, discreteCovariate,
        discreteCovariateCount, discreteCovariateIds, discreteCovariates,
        environmentFactors, quantitativeEnvironment);
    eigenMatrix covariates = std::move(design.matrix);
    const int covariateCount = design.columnCount;

    std::vector<std::string> variableNames;
    std::vector<std::string> heritabilityNames;
    REMLComponentNames::appendUnivariate(variableNames, heritabilityNames, 1, 0, 0);

    LOGGER << "\nPerforming MLM association analyses (leave-one-chromosome-out) ..."
           << std::endl;

    std::vector<int> kp;
    match_legacy_ids(commonIds, grmIds, kp);
    std::vector<int> componentIndices(2);
    componentIndices[0] = 0;
    componentIndices[1] = 1;
    std::vector<eigenMatrix> components(componentIndices.size());
    components[1] = eigenMatrix::Identity(sampleCount, sampleCount);

    double phenotypicVariance = 0.0;
    int method = options_.remlMethod;
    bool informationNotInvertible = false;
    int vInverseMethod = 0;
    REMLAnalysis::Components<Scalar> sparseComponents;
    REMLAnalysis::Components<Scalar> originalComponentsSparse;
    std::vector<std::vector<int>> componentLayout;
    std::vector<std::vector<int>> previousLayout;
    std::vector<double> fixedCorrelationValues;
    eigenVector fixedEffects;
    eigenMatrix inverseV;
    eigenMatrix projection;
    const std::vector<int> reducedComponentIndices;
    std::vector<double> priorProportions = options_.priorProportions;
    std::vector<double> priorVariances = options_.priorVariances;

    std::vector<MLMALOCO::Evaluation<Scalar>> evaluations =
        MLMALOCO::evaluate<Scalar>(std::move(state), kp, sampleCount,
                                   priorProportions, priorVariances,
                                   [&](int chromosome, MLMA::Matrix<Scalar> locoGrm, float*,
                                       unsigned long chromosomeSampleCount, std::vector<double>& priors,
                                       std::vector<double>& priorVars) {
                                       LOGGER << "\n-----------------------------------\n#Chr "
                                              << chromosome << ":" << std::endl;
                                       extract_chr(chromosome, chromosome);

                                       components[0] = std::move(locoGrm);

                                       const int currentSampleCount = static_cast<int>(chromosomeSampleCount);
                                       const REMLAnalysis::Input<Scalar> input{
                                           components, componentIndices, reducedComponentIndices, covariates,
                                           phenotype, variableNames, heritabilityNames, currentSampleCount,
                                           phenotypicVariance, 0.0, priors, priorVars, false, false, false,
                                           false, options_.maxIterations, options_.fixedVariance,
                                           options_.forceConverge, options_.noConverge,
                                           options_.allowConstrainedRun, options_.inversion, inverseV,
                                           projection, method, informationNotInvertible, vInverseMethod,
                                           sparseComponents, originalComponentsSparse, componentLayout,
                                           previousLayout, fixedCorrelationValues, false, true, true,
                                           options_.noConstraint, true, true, false, fixedEffects,
                                           REMLReport::CaseControl{false, 0.0, -2.0},
                                           REMLReport::CaseControl{false, 0.0, -2.0}, fid_, pid_, keep_, out_};
                                       REMLAnalysis::Result<Scalar> result = REMLAnalysis::run(input);
                                       std::vector<float> associationPhenotypes = MLMA::associationPhenotype<Scalar>(
                                           phenotype, covariates, fixedEffects, noAdjustCovariates);
                                       priors.clear();
                                       priorVars.resize(result.variance.size());
                                       for (int i = 0; i < static_cast<int>(result.variance.size()); i++) {
                                           priorVars[i] = result.variance[i];
                                       }
                                       projection.resize(0, 0);
                                       components[0].resize(0, 0);

                                       const int markerCount = static_cast<int>(include_.size());
                                       MLMA::BlockReader readBlock = [this](int start, int count) {
                                           std::vector<int> indices(count);
                                           for (int k = start, l = 0; l < count; k++, l++) indices[l] = k;
                                           Eigen::MatrixXf block;
                                           make_XMat_subset(block, indices, false);
                                           return block;
                                       };
                                       eigenVector beta;
                                       eigenVector se;
                                       eigenVector pval;
                                       if (noAdjustCovariates) {
                                           MLMA::Inverse inverse = [](int size, float* matrix) {
                                               double logdet = 0.0;
                                               return MLMA::invertFlatLU(size, matrix, logdet);
                                           };
                                           MLMA::CovariateInput<Scalar> associationInput{
                                               associationPhenotypes.data(), inverseV, covariates, covariateCount,
                                               currentSampleCount, markerCount, readBlock, inverse};
                                           MLMA::Result<Scalar> association =
                                               MLMA::runWithCovariates<Scalar>(associationInput);
                                           beta = std::move(association.beta);
                                           se = std::move(association.se);
                                           pval = std::move(association.pval);
                                       } else {
                                           MLMA::Input<Scalar> associationInput{
                                               associationPhenotypes.data(), inverseV, currentSampleCount, markerCount, readBlock};
                                           MLMA::Result<Scalar> association = MLMA::run<Scalar>(associationInput);
                                           beta = std::move(association.beta);
                                           se = std::move(association.se);
                                           pval = std::move(association.pval);
                                       }

                                       include_ = originalInclude;
                                       snp_name_map_ = originalSnpNameMap;
                                       LOGGER << "-----------------------------------" << std::endl;
                                       return MLMA::Result<Scalar>{
                                           std::move(beta), std::move(se), std::move(pval)};
                                   });

    const std::string filename = out_ + ".loco.mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << include_.size() << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    MLMA::writeAssociationHeader(ofile);
    for (std::size_t c = 0; c < evaluations.size(); c++) {
        for (std::size_t i = 0; i < evaluations[c].markers.size(); i++) {
            const int j = evaluations[c].markers[i];
            MLMA::AssociationRecord record{chr_[j], snp_name_[j], bp_[j], ref_A_[j],
                                           other_A_[j], 0.5 * mu_[j], evaluations[c].association.beta[i],
                                           evaluations[c].association.se[i], evaluations[c].association.pval[i]};
            MLMA::writeAssociationRow(ofile, record);
        }
    }
    ofile.close();
}
