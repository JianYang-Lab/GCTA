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
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void MLMAWorkflow::run() {
    _within_family = _options.withinFamily;
    _grm_bin_flag = _options.inputBinary;

    const bool quantitativeCovariate = !_options.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !_options.covariateFile.empty();
    bool noAdjustCovariates = _options.noAdjustCovariates;
    if (!quantitativeCovariate && !discreteCovariate) noAdjustCovariates = false;

    bool grmFlag = !_options.grmFile.empty();
    if (_options.multiGrm) grmFlag = false;
    const bool subtractGrmFlag = !_options.subtractGrmFile.empty();
    if (subtractGrmFlag && _options.multiGrm) {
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

    if (_options.phenotypeFile.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        _options.phenotypeFile, _options.selectedTrait);
    phenotypeIds = std::move(phenotypes.rows.ids);
    phenotypeValues = std::move(phenotypes.rows.values);
    if (_id_map.empty()) {
        _fid = std::move(phenotypes.familyIds);
        _pid = std::move(phenotypes.individualIds);
        _indi_num = _fid.size();
        init_keep();
    }
    update_id_map_kp(phenotypeIds, _id_map, _keep);
    if (quantitativeCovariate) {
        REMLInput::Rows rows;
        quantitativeCovariateCount = REMLInput::readCovariates(
            _options.quantitativeCovariateFile, rows, true);
        quantitativeCovariateIds = std::move(rows.ids);
        quantitativeCovariates = std::move(rows.values);
        update_id_map_kp(quantitativeCovariateIds, _id_map, _keep);
    }
    if (discreteCovariate) {
        REMLInput::Rows rows;
        discreteCovariateCount = REMLInput::readCovariates(
            _options.covariateFile, rows, false);
        discreteCovariateIds = std::move(rows.ids);
        discreteCovariates = std::move(rows.values);
        update_id_map_kp(discreteCovariateIds, _id_map, _keep);
    }
    // The GRM reads below will overwrite _keep.
    if (_keep.size() < 1) {
        LOGGER.e(0, "no individual is in common among the input files.");
    }

    if (subtractGrmFlag) {
        grmFiles.push_back(_options.grmFile);
        grmFiles.push_back(_options.subtractGrmFile);
        for (std::size_t i = 0; i < grmFiles.size(); i++) {
            read_grm(grmFiles[i], grmIds, false, true, true);
            update_id_map_kp(grmIds, _id_map, _keep);
        }
    } else {
        if (grmFlag) {
            grmFiles.push_back(_options.grmFile);
            read_grm(_options.grmFile, grmIds, true, false, true);
            update_id_map_kp(grmIds, _id_map, _keep);
        } else if (_options.multiGrm) {
            read_grm_filenames(_options.grmFile, grmFiles, false);
            for (std::size_t i = 0; i < grmFiles.size(); i++) {
                read_grm(grmFiles[i], grmIds, false, true, true);
                update_id_map_kp(grmIds, _id_map, _keep);
            }
        } else {
            grmFiles.push_back("NA");
            make_grm_mkl(_options.inbred);
            for (std::size_t i = 0; i < _keep.size(); i++) {
                grmIds.push_back(_fid[_keep[i]] + ":" + _pid[_keep[i]]);
            }
        }
    }

    REMLSampleLayout::SampleMap sampleMap =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    std::vector<std::string> commonIds = std::move(sampleMap.ids);
    std::map<std::string, int> commonIdRows = std::move(sampleMap.idRows);
    const int sampleCount = static_cast<int>(_keep.size());
    if (sampleCount < 1) LOGGER.e(0, "no individual is in common in the input files.");
    LOGGER << sampleCount << " individuals are in common in these files." << std::endl;

    eigenVector phenotype = REMLSampleLayout::fillPhenotype<Scalar>(
        commonIdRows, sampleCount, phenotypeIds, phenotypeValues, _options.selectedTrait);

    std::vector<int> componentIndices;
    std::vector<eigenMatrix> components;
    std::vector<int> kp;
    if (subtractGrmFlag) {
        componentIndices = REMLEnvironment::componentIndices(1, 0, 0);
        components.resize(componentIndices.size());

        LOGGER << "\nReading the primary GRM from [" << grmFiles[1] << "] ..." << std::endl;
        read_grm(grmFiles[1], grmIds, true, false, false);
        match_legacy_ids(commonIds, grmIds, kp);
        MLMA::AlignedGrm<Scalar> aligned = MLMA::alignGrm<Scalar>(_grm, _grm_N, kp);
        components[0] = std::move(aligned.values);
        Eigen::MatrixXf baseCounts = std::move(aligned.counts);

        LOGGER << "\nReading the secondary GRM from [" << grmFiles[0] << "] ..." << std::endl;
        read_grm(grmFiles[0], grmIds, true, false, false);
        LOGGER << "\nSubtracting [" << grmFiles[1] << "] from [" << grmFiles[0] << "] ..." << std::endl;
        match_legacy_ids(commonIds, grmIds, kp);
        MLMA::subtractGrm<Scalar>(components[0], baseCounts, _grm, _grm_N, kp);
        _grm.resize(0, 0);
        _grm_N.resize(0, 0);
    } else {
        componentIndices = REMLEnvironment::componentIndices(
            static_cast<int>(grmFiles.size()), 0, 0);
        components.resize(componentIndices.size());
        if (grmFlag) {
            match_legacy_ids(commonIds, grmIds, kp);
            components[0] = GRMAlignment::copyMatrix<Scalar>(_grm, kp);
            _grm.resize(0, 0);
        } else if (_options.multiGrm) {
            LOGGER << "There are " << grmFiles.size()
                   << " GRM file names specified in the file [" << _options.grmFile << "]." << std::endl;
            for (std::size_t i = 0; i < grmFiles.size(); i++) {
                LOGGER << "Reading the GRM from the " << i + 1 << "th file ..." << std::endl;
                read_grm(grmFiles[i], grmIds, true, false, true);
                match_legacy_ids(commonIds, grmIds, kp);
                components[i] = GRMAlignment::alignMatrix<Scalar>(_grm, kp);
            }
        } else {
            match_legacy_ids(commonIds, grmIds, kp);
            components[0] = MLMA::copyFlatGrm<Scalar>(_grm_mkl, sampleCount, kp);
            delete[] _grm_mkl;
            _grm_mkl = nullptr;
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
    if (_options.withinFamily) {
        WithinFamilyREML::sparsify<Scalar>(
            components, sparseComponents, componentIndices, sampleCount);
        components.clear();
    }

    LOGGER << "\nPerforming MLM association analyses"
           << (subtractGrmFlag ? "" : " (including the candidate SNP)") << " ..." << std::endl;

    double phenotypicVariance = 0.0;
    int method = _options.remlMethod;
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
        _options.priorProportions, _options.priorVariances, false, _options.withinFamily,
        false, false, _options.maxIterations, _options.fixedVariance,
        _options.forceConverge, _options.noConverge, _options.allowConstrainedRun,
        _options.inversion, inverseV, projection, method, informationNotInvertible,
        vInverseMethod, sparseComponents, originalComponentsSparse, componentLayout,
        previousLayout, fixedCorrelationValues, false, true, true, _options.noConstraint,
        true, true, false, fixedEffects, REMLReport::CaseControl{false, 0.0, -2.0},
        REMLReport::CaseControl{false, 0.0, -2.0}, _fid, _pid, _keep, _out};
    REMLAnalysis::Result<Scalar> result = REMLAnalysis::run(input);
    std::vector<double> variance(result.variance.size());
    for (int i = 0; i < static_cast<int>(result.variance.size()); i++) {
        variance[i] = result.variance[i];
    }
    projection.resize(0, 0);
    components.clear();

    std::vector<float> y = MLMA::associationPhenotype<Scalar>(
        phenotype, covariates, fixedEffects, noAdjustCovariates);

    if (_mu.empty()) calcu_mu();
    const int markerCount = static_cast<int>(_include.size());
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
            y.data(), inverseV, covariates, covariateCount, sampleCount, markerCount,
            readBlock, inverse};
        MLMA::Result<Scalar> association = MLMA::runWithCovariates<Scalar>(associationInput);
        beta = std::move(association.beta);
        se = std::move(association.se);
        pval = std::move(association.pval);
    } else {
        MLMA::Input<Scalar> associationInput{
            y.data(), inverseV, sampleCount, markerCount, readBlock};
        MLMA::Result<Scalar> association = MLMA::run<Scalar>(associationInput);
        beta = std::move(association.beta);
        se = std::move(association.se);
        pval = std::move(association.pval);
    }
    delete[] _geno_mkl;
    _geno_mkl = nullptr;

    const std::string filename = _out + ".mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << markerCount << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    MLMA::writeAssociationHeader(ofile);
    for (int i = 0; i < markerCount; i++) {
        const int j = _include[i];
        MLMA::AssociationRecord record{_chr[j], _snp_name[j], _bp[j], _ref_A[j],
                                       _other_A[j], 0.5 * _mu[j], beta[i], se[i], pval[i]};
        MLMA::writeAssociationRow(ofile, record);
    }
    ofile.close();
}

void MLMAWorkflow::runLoco() {
    _within_family = false;

    const bool quantitativeCovariate = !_options.quantitativeCovariateFile.empty();
    const bool discreteCovariate = !_options.covariateFile.empty();
    bool noAdjustCovariates = _options.noAdjustCovariates;
    if (!quantitativeCovariate && !discreteCovariate) noAdjustCovariates = false;

    int quantitativeCovariateCount = 0;
    int discreteCovariateCount = 0;
    std::vector<std::string> phenotypeIds;
    std::vector<std::vector<std::string>> phenotypeValues;
    std::vector<std::string> quantitativeCovariateIds;
    std::vector<std::vector<std::string>> quantitativeCovariates;
    std::vector<std::string> discreteCovariateIds;
    std::vector<std::vector<std::string>> discreteCovariates;

    if (_options.phenotypeFile.empty()) {
        LOGGER.e(0, "no file name in --pheno.");
    }
    REMLInput::Phenotypes phenotypes = REMLInput::readPhenotypes(
        _options.phenotypeFile, _options.selectedTrait);
    phenotypeIds = std::move(phenotypes.rows.ids);
    phenotypeValues = std::move(phenotypes.rows.values);
    if (_id_map.empty()) {
        _fid = std::move(phenotypes.familyIds);
        _pid = std::move(phenotypes.individualIds);
        _indi_num = _fid.size();
        init_keep();
    }
    update_id_map_kp(phenotypeIds, _id_map, _keep);
    if (quantitativeCovariate) {
        REMLInput::Rows rows;
        quantitativeCovariateCount = REMLInput::readCovariates(
            _options.quantitativeCovariateFile, rows, true);
        quantitativeCovariateIds = std::move(rows.ids);
        quantitativeCovariates = std::move(rows.values);
        update_id_map_kp(quantitativeCovariateIds, _id_map, _keep);
    }
    if (discreteCovariate) {
        REMLInput::Rows rows;
        discreteCovariateCount = REMLInput::readCovariates(
            _options.covariateFile, rows, false);
        discreteCovariateIds = std::move(rows.ids);
        discreteCovariates = std::move(rows.values);
        update_id_map_kp(discreteCovariateIds, _id_map, _keep);
    }
    const int sampleCount = static_cast<int>(_keep.size());
    if (sampleCount < 1) LOGGER.e(0, "no individual is in common among the input files.");
    LOGGER << sampleCount << " individuals are in common in these files." << std::endl;

    MLMA::LocoChromosomes locoChromosomes =
        MLMA::locoChromosomes(_chr, _autosome_num);
    if (locoChromosomes.unique.size() < 2) {
        LOGGER.e(0, "There is only one chromosome. The MLM leave-on-chromosome-out (LOCO) analysis requires at least two chromosomes.");
    }
    const std::vector<int> chromosomes = locoChromosomes.autosomes;
    const std::vector<int> originalInclude(_include);
    const std::map<std::string, int> originalSnpNameMap(_snp_name_map);
    LOGGER << std::endl;
    if (_mu.empty()) calcu_mu();
    LOGGER << "\nCalculating the genetic relationship matrix for each of the "
           << chromosomes.size() << " chromosomes ... " << std::endl;
    MLMALOCO::State state = MLMALOCO::build(chromosomes, [&](int chromosome) {
        LOGGER << "Chr " << chromosome << ":" << std::endl;
        extract_chr(chromosome, chromosome);
        make_grm_mkl(_options.inbred);

        std::vector<int> markers(_include);
        const unsigned long markerCount = static_cast<unsigned long>(_include.size());
        _include = originalInclude;
        _snp_name_map = originalSnpNameMap;
        MLMALOCO::Built built{std::move(markers), markerCount,
                              std::unique_ptr<float[]>(_grm_mkl),
                              std::unique_ptr<float[]>(_geno_mkl)};
        _grm_mkl = nullptr;
        _geno_mkl = nullptr;
        return built;
    });

    std::vector<std::string> grmIds;
    for (std::size_t i = 0; i < _keep.size(); i++) {
        grmIds.push_back(_fid[_keep[i]] + ":" + _pid[_keep[i]]);
    }
    REMLSampleLayout::SampleMap sampleMap =
        REMLSampleLayout::makeSampleMap(_fid, _pid, _keep);
    std::vector<std::string> commonIds = std::move(sampleMap.ids);
    std::map<std::string, int> commonIdRows = std::move(sampleMap.idRows);

    eigenVector phenotype = REMLSampleLayout::fillPhenotype<Scalar>(
        commonIdRows, sampleCount, phenotypeIds, phenotypeValues, _options.selectedTrait);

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
    int method = _options.remlMethod;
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
    std::vector<double> priorProportions = _options.priorProportions;
    std::vector<double> priorVariances = _options.priorVariances;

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
                                           false, _options.maxIterations, _options.fixedVariance,
                                           _options.forceConverge, _options.noConverge,
                                           _options.allowConstrainedRun, _options.inversion, inverseV,
                                           projection, method, informationNotInvertible, vInverseMethod,
                                           sparseComponents, originalComponentsSparse, componentLayout,
                                           previousLayout, fixedCorrelationValues, false, true, true,
                                           _options.noConstraint, true, true, false, fixedEffects,
                                           REMLReport::CaseControl{false, 0.0, -2.0},
                                           REMLReport::CaseControl{false, 0.0, -2.0}, _fid, _pid, _keep, _out};
                                       REMLAnalysis::Result<Scalar> result = REMLAnalysis::run(input);
                                       std::vector<float> y = MLMA::associationPhenotype<Scalar>(
                                           phenotype, covariates, fixedEffects, noAdjustCovariates);
                                       priors.clear();
                                       priorVars.resize(result.variance.size());
                                       for (int i = 0; i < static_cast<int>(result.variance.size()); i++) {
                                           priorVars[i] = result.variance[i];
                                       }
                                       projection.resize(0, 0);
                                       components[0].resize(0, 0);

                                       const int markerCount = static_cast<int>(_include.size());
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
                                               y.data(), inverseV, covariates, covariateCount,
                                               currentSampleCount, markerCount, readBlock, inverse};
                                           MLMA::Result<Scalar> association =
                                               MLMA::runWithCovariates<Scalar>(associationInput);
                                           beta = std::move(association.beta);
                                           se = std::move(association.se);
                                           pval = std::move(association.pval);
                                       } else {
                                           MLMA::Input<Scalar> associationInput{
                                               y.data(), inverseV, currentSampleCount, markerCount, readBlock};
                                           MLMA::Result<Scalar> association = MLMA::run<Scalar>(associationInput);
                                           beta = std::move(association.beta);
                                           se = std::move(association.se);
                                           pval = std::move(association.pval);
                                       }

                                       _include = originalInclude;
                                       _snp_name_map = originalSnpNameMap;
                                       LOGGER << "-----------------------------------" << std::endl;
                                       return MLMA::Result<Scalar>{
                                           std::move(beta), std::move(se), std::move(pval)};
                                   });

    const std::string filename = _out + ".loco.mlma";
    LOGGER << "\nSaving the results of the mixed linear model association analyses of "
           << _include.size() << " SNPs to [" + filename + "] ..." << std::endl;
    std::ofstream ofile(filename.c_str());
    if (!ofile) LOGGER.e(0, "cannot open the file [" + filename + "] to write.");
    MLMA::writeAssociationHeader(ofile);
    for (std::size_t c = 0; c < evaluations.size(); c++) {
        for (std::size_t i = 0; i < evaluations[c].markers.size(); i++) {
            const int j = evaluations[c].markers[i];
            MLMA::AssociationRecord record{_chr[j], _snp_name[j], _bp[j], _ref_A[j],
                                           _other_A[j], 0.5 * _mu[j], evaluations[c].association.beta[i],
                                           evaluations[c].association.se[i], evaluations[c].association.pval[i]};
            MLMA::writeAssociationRow(ofile, record);
        }
    }
    ofile.close();
}
