/*
   GCTA: a tool for Genome-wide Complex Trait Analysis

   FastFAM regression

   Depends on the class of genotype

   Developed by Zhili Zheng<zhilizheng@outlook.com>

   This file is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
   GNU General Public License for more details.

   A copy of the GNU General Public License is attached along with this program.
   If not, see <http://www.gnu.org/licenses/>.
*/
#include "infra/numeric_backend.h"

#include "analysis/fastgwa/FastFAM.h"

#include "analysis/fastbat/SPA.h"
#include "analysis/grm/SparseGRM.h"
#include "analysis/he/HE.h"
#include "analysis/stat/StatLib.h"

#include "cli/OptionFile.h"

#include "individual/Covar.h"
#include "individual/Geno.h"
#include "individual/Marker.h"
#include "individual/Pheno.h"

#include "infra/Logger.h"
#include "infra/matrix_inverse.h"
#include "infra/vector_utils.h"

#include <Eigen/Core>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/join.hpp>
#include <boost/random.hpp>
#include <boost/random/normal_distribution.hpp>
#include <omp.h>

#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <functional>
#include <iomanip>
#include <ios>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <ostream>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

struct InvItem {
    int32_t row;
    int32_t col;
    double val;
};

struct MDLHeader {
    char magic[5];
    uint32_t num_indi;
    bool fam_flag;
    bool isGrammar;
    uint64_t pheno_vec_start;
    bool covarFlag;
    uint64_t covar_vec_start;
    uint32_t covar_vec_cols;
    uint64_t inverseVarianceStart;
    uint32_t inverseVarianceItems;
    double grammarGamma;
    bool has_envir;
    double varianceResidualSaved;
    uint64_t envir_vec_start;
};

std::map<std::string, std::string> FastFAM::options;
std::map<std::string, double> FastFAM::options_d;
std::vector<std::string> FastFAM::processFunctions;

void FastFAM::loadBinModel() {
    LOGGER << "Loading saved GLM model file prefixed with [" << options["model_file"] << "]..." << std::endl;
    LOGGER << "Note: phenotype, covariates, sparse GRM and association test methods are included in the model file, thus these flags will be ignored." << std::endl;
    std::string model_file = options["model_file"] + ".mdl";

    std::string id_file = model_file + ".id";
    std::vector<std::string> modelIDs = Pheno::read_sublist(id_file);
    num_indi = modelIDs.size();

    uint32_t sample_keep_geno = pheno->count_keep();
    std::vector<std::string> sampleIDs = pheno->get_id(0, sample_keep_geno - 1, "\t");
    std::vector<uint32_t> id1, id2;
    commonIndicesSortedFirst(sampleIDs, modelIDs, id1, id2);
    if (id2.size() != num_indi) {
        LOGGER.e(0, "some sample IDs in the saved model file do not exist in the genotype file.");
    }

    pheno->filter_keep_index(id1);
    LOGGER << "  " << num_indi << " valid individuals to be included." << std::endl;

    fam_flag = true;
    covarFlag = true;
    if (fam_flag) {
        options["grmsparse_file"] = "demo";
    }

    std::string bin_file = model_file + ".bin2";
    FILE* ibin = fopen(bin_file.c_str(), "rb");
    if (!ibin) {
        LOGGER.e(0, "can't open file [" + bin_file + "] to read.");
    }
    char magic[5];
    if (fread(magic, sizeof(char), 5, ibin) != 5) {
        LOGGER.e(0, "can't read magic number.");
    }
    if (strcmp(magic, "fGLM") != 0) {
        LOGGER.e(0, "wrong header in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    uint32_t num_indi2;
    if (fread(&num_indi2, sizeof(uint32_t), 1, ibin) != 1) {
        LOGGER.e(0, "can't read sample size.");
    }
    if (num_indi != num_indi2) {
        LOGGER.e(0, "incorrect number of individuals in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    uint32_t covar_col;
    if (fread(&covar_col, sizeof(uint32_t), 1, ibin) != 1) {
        LOGGER.e(0, "can't read number of covariates in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    num_covar = covar_col;

    if (fread(&bPreciseCovar, sizeof(bool), 1, ibin) != 1) {
        LOGGER.e(0, "can't read covariate flag");
    }

    if (fread(&taoVal, sizeof(double), 1, ibin) != 1) {
        LOGGER.e(0, "can't find tao value in [" + bin_file + "]. This file can only be generated from GCTA.");
    }

    if (fread(&grammarGamma, sizeof(double), 1, ibin) != 1) {
        LOGGER.e(0, "can't find c_inf in [" + bin_file + "]. This file can only be generated from GCTA.");
    }
    mu.resize(num_indi);
    phenoVec.resize(num_indi);
    covar.resize(num_indi, covar_col);
    covariatePseudoInverse.resize(covar_col, num_indi);

    auto* tempVec = new double[num_indi];
    if (fread(tempVec, sizeof(double), num_indi, ibin) != num_indi) {
        LOGGER.e(0, "failed to read mu.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi; i++) {
        mu[i] = tempVec[id2[i]];
    }

    if (fread(tempVec, sizeof(double), num_indi, ibin) != num_indi) {
        LOGGER.e(0, "failed to read phenotype.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi; i++) {
        phenoVec[i] = tempVec[id2[i]];
    }
    delete[] tempVec;
    uint64_t num_covar_elements = (uint64_t)num_indi * covar_col;
    auto* tempCovar = new double[num_covar_elements];
    // covariate
    if (fread(tempCovar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read covariates from the saved model.");
    }
    for (uint64_t i = 0; i < covar_col; i++) {
        uint64_t cur_base = i * num_indi;
        for (uint64_t j = 0; j < num_indi; j++) {
            covar(j, i) = tempCovar[cur_base + id2[j]];
        }
    }
    // covariate pseudoinverse
    if (fread(tempCovar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read H from the saved model.");
    }
    for (uint64_t i = 0; i < num_indi; i++) {
        uint64_t cur_base = id2[i] * covar_col;
        for (uint64_t j = 0; j < covar_col; j++) {
            covariatePseudoInverse(j, i) = tempCovar[cur_base + j];
        }
    }
    delete[] tempCovar;

    initVar();

    fclose(ibin);
    LOGGER << "  loaded successfully." << std::endl;
}

void FastFAM::loadModel() {
    bBinary = false;
    LOGGER << "Loading saved model file prefixed with [" << options["model_file"] << "]..." << std::endl;
    LOGGER << "Note: phenotype, covariates, sparse GRM and association test methods are included in the model file, thus these flags will be ignored." << std::endl;
    std::string model_file = options["model_file"] + ".mdl";

    std::string id_file = model_file + ".id";
    std::vector<std::string> modelIDs = Pheno::read_sublist(id_file);
    num_indi = modelIDs.size();

    uint32_t sample_keep_geno = pheno->count_keep();
    std::vector<std::string> sampleIDs = pheno->get_id(0, sample_keep_geno - 1, "\t");
    std::vector<uint32_t> id1, id2;
    commonIndicesSortedFirst(sampleIDs, modelIDs, id1, id2);
    if (id2.size() != num_indi) {
        LOGGER.e(0, "Some sample IDs in the saved model file do not exist in genotype file!");
    }

    pheno->filter_keep_index(id1);
    LOGGER << "  " << num_indi << " valid individuals to be included." << std::endl;

    MDLHeader head;
    std::string bin_file = model_file + ".bin";
    FILE* ibin = fopen(bin_file.c_str(), "rb");
    if (!ibin) {
        LOGGER.e(0, "can't open file [" + bin_file + "] to read.");
    }
    if (fread(&head, sizeof(MDLHeader), 1, ibin) != 1) {
        LOGGER.e(0, "can't read header in [" + bin_file + "].");
    }
    if (strcmp(head.magic, "fGWA") != 0) {
        LOGGER.e(0, "incorrect header in [" + bin_file + "]. This file can only be generated from GCTA model.");
    }
    if (head.num_indi != modelIDs.size()) {
        LOGGER.e(0, "the sample IDs in the saved model is different from that in genotype data file!");
    }
    fam_flag = head.fam_flag;
    if (fam_flag) {
        options["grmsparse_file"] = "demo";
    }

    bGrammar = head.isGrammar;
    if (fam_flag && bGrammar) {
        options["grammar"] = "yes";
    }

    covarFlag = head.covarFlag;
    grammarGamma = head.grammarGamma;

    has_envir = head.has_envir;
    if (has_envir) {
        options["envir"] = "yes";
    }

    varianceResidualSaved = head.varianceResidualSaved;

    // read the phenotype
    LOGGER << "  loading phenotypes..." << std::endl;
    double* phenoP;
    auto* tempP = new double[num_indi];
    if (has_envir) {
        inverseVariancePhenotype.resize(num_indi);
        phenoP = inverseVariancePhenotype.data();
    } else if ((fam_flag && (!bGrammar)) || (!fam_flag)) {
        phenoVec.resize(num_indi);
        phenoP = phenoVec.data();
    } else {
        inverseVariancePhenotypeScaled.resize(num_indi);
        phenoP = inverseVariancePhenotypeScaled.data();
    }
    fseek(ibin, head.pheno_vec_start, SEEK_SET);
    if (fread(tempP, sizeof(double), num_indi, ibin) != num_indi) {
        LOGGER.e(0, "failed to read phenotype from the saved model.");
    }
    // switch order;
    for (std::size_t i = 0; i < num_indi; i++) {
        phenoP[i] = tempP[id2[i]];
    }
    delete[] tempP;

    // read covariates
    LOGGER << "  loading covariates..." << std::endl;
    uint64_t num_covar_elements = (uint64_t)num_indi * head.covar_vec_cols;
    fseek(ibin, head.covar_vec_start, SEEK_SET);
    this->covar.resize(num_indi, head.covar_vec_cols);
    auto* tempCovar = new double[num_covar_elements];
    if (fread(tempCovar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
        LOGGER.e(0, "failed to read covariates from the saved model.");
    }
    for (uint64_t i = 0; i < head.covar_vec_cols; i++) {
        uint64_t cur_base = i * num_indi;
        for (uint64_t j = 0; j < num_indi; j++) {
            covar(j, i) = tempCovar[cur_base + id2[j]];
        }
    }

    if (covarFlag) {
        LOGGER << "  loading " << head.covar_vec_cols << " covariates..." << std::endl;
        covariatePseudoInverse.resize(head.covar_vec_cols, num_indi);
        if (fread(tempCovar, sizeof(double), num_covar_elements, ibin) != num_covar_elements) {
            LOGGER.e(0, "failed to read covariates from the saved model.");
        }
        for (uint64_t i = 0; i < num_indi; i++) {
            uint64_t cur_base = id2[i] * head.covar_vec_cols;
            for (uint64_t j = 0; j < head.covar_vec_cols; j++) {
                covariatePseudoInverse(j, i) = tempCovar[cur_base + j];
            }
        }
    }
    delete[] tempCovar;

    // read the environment variable
    if (has_envir) {
        LOGGER << "  loading the environment variable..." << std::endl;
        double* envirE;
        auto* tempE = new double[num_indi];
        envir_vec_scaled.resize(num_indi);
        envirE = envir_vec_scaled.data();
        fseek(ibin, head.envir_vec_start, SEEK_SET);
        if (fread(tempE, sizeof(double), num_indi, ibin) != num_indi) {
            LOGGER.e(0, "failed to read the environment variable from the saved model.");
        }
        // switch order;
        for (std::size_t i = 0; i < num_indi; i++) {
            envirE[i] = tempE[id2[i]];
        }
        delete[] tempE;
    }

    if (fam_flag && (!bGrammar)) {
        LOGGER << "  loading V matrix..." << std::endl;
        std::vector<size_t> lookup = argsort(id2);

        std::vector<uint32_t> vi, vj;
        std::vector<double> val;
        vi.resize(head.inverseVarianceItems);
        vj.resize(head.inverseVarianceItems);
        val.resize(head.inverseVarianceItems);

        inverseVariance.resize(num_indi, num_indi);

        uint32_t cur_item = 0;
        InvItem item;
        while (cur_item < head.inverseVarianceItems) {
            if (fread(&item, sizeof(item), 1, ibin) == 1) {
                vi[cur_item] = lookup[item.row];
                vj[cur_item] = lookup[item.col];
                val[cur_item] = item.val;

                cur_item++;
            } else {
                LOGGER.e(0, "failed to read the V inverse from the saved model.");
            }
        }
        // reorder
        std::vector<size_t> ordIndex = argsort(vj, vi);
        for (std::size_t i = 0; i < head.inverseVarianceItems; i++) {
            uint32_t idx = ordIndex[i];
            inverseVariance.insert(vi[idx], vj[idx]) = val[idx];
        }
    }

    inverseVariance.finalize();
    inverseVariance.makeCompressed();
    fclose(ibin);
    LOGGER << "  loaded successfully." << std::endl;
}

FastFAM::FastFAM() {

    pheno = new Pheno();
    marker = new Marker();
    this->geno = new Geno(pheno, marker);
    hasInfo = geno->getGenoHasInfo();

    num_indi = pheno->count_keep();

    if (options.find("binary") != options.end()) {
        bBinary = true;
    }

    if (options["model_file"] != "") {
        if (bBinary) {
            loadBinModel();
        } else {
            loadModel();
        }
        return;
    }

    if (options.find("grammar") != options.end()) {
        bGrammar = true;
    }

    if (options_d["seed"] == 0) {
        seed = pheno->getSeed();
    } else {
        seed = options_d["seed"];
        LOGGER << "Using random seed: " << seed << std::endl;
    }

    double varianceGenetic;
    double varianceResidual;
    bool flag_est_ge = true;
    if (options.find("G") != options.end()) {
        varianceGenetic = std::stod(options["G"]);
        varianceResidual = std::stod(options["E"]);
        flag_est_ge = false;
    }

    std::vector<std::string> ids;
    pheno->get_pheno(ids, phenos);
    if (ids.size() != num_indi) {
        LOGGER.e(0, "Did you forget to specify --pheno?");
    }

    // read covar
    std::vector<uint32_t> remain_index, remain_index_covar;
    bool has_covar = false;
    Covar covariate_source;
    if (covariate_source.getCommonSampleIndex(ids, remain_index, remain_index_covar)) {
        has_covar = true;
        LOGGER.i(0, std::to_string(remain_index.size()) + " overlapping individuals with non-missing data to be included from the covariate file(s).");
        if (covariate_source.hasEnvir()) {
            has_envir = true;
        } else {
            has_envir = false;
        }
    } else {
        // have covariates, no overlapped
        if (covariate_source.hasCovar()) {
            LOGGER.e(0, "no overlapping individual with non-missing data to be included from the covariate file(s).");
        } else {
            // no covariates
            remain_index.resize(ids.size());
            std::iota(remain_index.begin(), remain_index.end(), 0);
        }
    }

    std::vector<std::string> remain_ids(remain_index.size());
    std::transform(remain_index.begin(), remain_index.end(), remain_ids.begin(), [&ids](size_t pos) { return ids[pos]; });

    // read fam
    std::string ffam_file = "";
    fam_flag = true;
    if (options.find("grmsparse_file") != options.end()) {
        ffam_file = options["grmsparse_file"];
    } else {
        fam_flag = false;
    }

    // index in ids when merge to spare fam
    std::vector<uint32_t> remain_index_fam;
    SpMat fam;

    if (fam_flag) {
        readSparseGRM(ffam_file, fam, remain_ids, remain_index_fam);
    } else {
        remain_index_fam.resize(remain_ids.size());
        std::iota(remain_index_fam.begin(), remain_index_fam.end(), 0);
    }

    int n_remain_index_fam = remain_index_fam.size();

    // reorder phenotype, covar
    std::vector<double> remain_phenos(n_remain_index_fam);
    std::vector<std::string> remain_ids_fam(n_remain_index_fam);
    std::vector<uint32_t> total_remain_index(n_remain_index_fam);
    for (int i = 0; i != n_remain_index_fam; i++) {
        uint32_t source_index = remain_index[remain_index_fam[i]];
        remain_phenos[i] = phenos[source_index];
        remain_ids_fam[i] = ids[source_index];
        total_remain_index[i] = source_index;
    }
    // fix pheno keep
    pheno->filter_keep_index(total_remain_index);
    num_indi = pheno->count_keep();
    LOGGER.i(0, "After matching all the files, " + std::to_string(remain_phenos.size()) + " individuals to be included in the analysis.");

    // standerdize the phenotype, and condition the covar
    phenoVec = Eigen::Map<Eigen::VectorXd>(remain_phenos.data(), remain_phenos.size());
    rawPhenoVec = phenoVec;

    // condition the covar
    if (has_covar) {
        std::vector<double> remain_covar;
        std::vector<uint32_t> remain_inds_index;
        covariate_source.getCovarX(remain_ids_fam, remain_covar, remain_inds_index);

        // get rid of duplicates
        int num_remain = remain_phenos.size();
        int num_remain_col = remain_covar.size() / num_remain;
        std::vector<int> remain_cols;
        for (int i = 0; i < num_remain_col; i++) {
            int baseIndex = i * num_remain;
            double first_value = remain_covar[baseIndex];
            int num_ident = 0;
            for (int j = 0; j < num_remain; j++) {
                if (std::abs(first_value - remain_covar[j + baseIndex]) < 1e-8) {
                    num_ident++;
                }
            }
            if (num_ident != num_remain) {
                remain_cols.push_back(i);
            }
        }

        int num_remain_col2 = remain_cols.size();
        if (num_remain_col2 != num_remain_col) {
            std::vector<double> remain_covar2;
            remain_covar2.reserve(num_remain_col2 * num_remain);
            LOGGER.w(0, "" + std::to_string(num_remain_col - num_remain_col2) + " duplicated covariates are removed.");
            for (int i = 0; i < num_remain_col2; i++) {
                int index2 = remain_cols[i] * num_remain;
                for (int j = 0; j < num_remain; j++) {
                    remain_covar2.push_back(remain_covar[index2 + j]);
                }
            }
            remain_covar = remain_covar2;
        }

        remain_covar.resize(remain_covar.size() + num_remain);
        std::fill(remain_covar.end() - num_remain, remain_covar.end(), 1.0);

        Eigen::MatrixXd concovar = Eigen::Map<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>>(remain_covar.data(), num_remain, remain_covar.size() / num_remain);

        covarFlag = true;
        makeIH(concovar);
        if (!bBinary) conditionCovarReg(phenoVec);
        if (options.find("save_pheno") != options.end()) {
            std::ofstream pheno_w((options["out"] + ".cphen").c_str());
            if (!pheno_w) LOGGER.e(0, "failed to write " + options["out"] + ".cphen");
            for (std::size_t k = 0; k < remain_ids_fam.size(); k++) {
                pheno_w << remain_ids_fam[k] << "\t" << phenoVec[k] << std::endl;
            }
            pheno_w.close();
        }

    } else {
        this->covar.resize(phenoVec.size(), 1);
        this->covar.setZero();
        this->covar = this->covar.array() + 1;
    }

    // scale the envir to mean 0 and variance 1
    if (has_envir) {
        std::vector<double> remain_envir;
        std::vector<uint32_t> remain_inds_index_2;
        covariate_source.getEnvirX(remain_ids_fam, remain_envir, remain_inds_index_2);
        envirVec = Eigen::Map<Eigen::VectorXd>(remain_envir.data(), remain_envir.size());
        Eigen::VectorXd envir_vec_centered = envirVec - Eigen::VectorXd::Ones(envirVec.size()) * (envirVec.mean());
        double envir_vec_sd = sqrt(envir_vec_centered.dot(envir_vec_centered) / (envir_vec_centered.size() - 1));
        envir_vec_scaled = envir_vec_centered / envir_vec_sd;
    }

    // joint covar
    if (options.find("adj_covar") != options.end() && covarFlag) {
        bPreciseCovar = true;
        LOGGER.i(0, "Fitting covariates jointly in the association analysis.");
        covarFlag = true;
    } else if (bBinary) {
        covarFlag = true;
    } else {
        covarFlag = false;
        // not usefull now but useful to REML
        this->covar.resize(phenoVec.size(), 1);
        this->covar.setZero();
        this->covar = this->covar.array() + 1;
    }

    if (bBinary) {
        initBinary(fam);
        return;
    }

    // Center
    double pheno_vec_mean = phenoVec.mean();
    phenoVec -= Eigen::VectorXd::Ones(phenoVec.size()) * pheno_vec_mean;

    double raw_mean = rawPhenoVec.mean();
    rawPhenoVec = rawPhenoVec.array() - raw_mean;

    double variancePhenotypic = phenoVec.array().square().sum() / (phenoVec.size() - 1);
    if (variancePhenotypic < 1e-5) {
        LOGGER.e(0, "the Vp is below 1e-5. Please check: 1. Is there a scaling issue with the phenotype? 2. Can the covariates explain all the Vp (e.g., phenotype is included as a covariate by accident)? 3. If it is a binary trait, is the prevalence very low?");
    }

    std::map<std::string, std::string> mtdString;
    mtdString["REML"] = "fastGWA-REML (grid search)";
    mtdString["HE"] = "Haseman-Elston regression";

    if (fam_flag) {

        if (options.find("inv_file") == options.end()) {
            // no saved inv file
            std::vector<double> relatednessValues;
            std::vector<double> phenotypeProducts;

            if (flag_est_ge) {

                double optimal_rho; // optimal hyperparameter

                if (has_envir) {

                    double grid_size = options_d["grid_size"];

                    LOGGER.i(0, "Estimating the genetic variance (Vg) by grid search and " + mtdString[options["VgEstMethod"]] + "...");
                    LOGGER.ts("HE");

                    LOGGER.i(0, "Hyperparameter for grid search ranges from 0 to 1.");

                    SpMat envir_scaled_diag(envir_vec_scaled.size(), envir_vec_scaled.size());
                    envir_scaled_diag = envir_vec_scaled.asDiagonal();
                    SpMat fam_temp;

                    std::vector<double> rho(grid_size); // Hyperparameter for grid search
                    std::vector<double> varianceGeneticGrid(grid_size);
                    bool fam_flag_temp;
                    std::vector<double> fam_flag_vec(grid_size);
                    std::vector<double> pvalue_temp(grid_size);
                    std::vector<double> log_likelihood_temp(grid_size);

                    int optimal_iter;

                    if (options["rel_only"] == "yes") { // to check the validity of using this method in G+G*E 2df test

                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            rho[iteration] = iteration / (grid_size - 1.0);

                            std::cout << std::endl;
                            LOGGER.i(0, "When hyperparameter = " + std::to_string(rho[iteration]) + ",");

                            fam_flag_temp = fam_flag;
                            fam_temp = rho[iteration] * fam + (1 - rho[iteration]) * envir_scaled_diag * fam * envir_scaled_diag;

                            LOGGER.i(0, "Use related pairs only.");
                            for (int k = 0; k < fam_temp.outerSize(); ++k) {
                                for (SpMat::InnerIterator it(fam_temp, k); it; ++it) {
                                    if (it.row() < it.col()) {
                                        relatednessValues.push_back(it.value());
                                        phenotypeProducts.push_back(phenoVec[it.row()] * phenoVec[it.col()]);
                                    }
                                }
                            }

                            varianceGeneticGrid[iteration] = HE::regress(phenotypeProducts, relatednessValues, fam_flag_temp, pvalue_temp[iteration]);
                            fam_flag_vec[iteration] = fam_flag_temp;

                            relatednessValues.clear();
                            phenotypeProducts.clear();
                        }

                        std::cout << std::endl;
                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(varianceGeneticGrid[iteration]) + ", " + "P = " + std::to_string(pvalue_temp[iteration]));
                        }
                        std::cout << std::endl;

                        optimal_iter = std::min_element(pvalue_temp.begin(), pvalue_temp.end()) - pvalue_temp.begin();
                        optimal_rho = rho[optimal_iter];
                        LOGGER.i(0, "The hyperparameter with the smallest p value is the optimal hyperparameter.");

                    } else {

                        for (int iteration = 0; iteration < grid_size; iteration++) {
                            rho[iteration] = iteration / (grid_size - 1.0);

                            std::cout << std::endl;
                            LOGGER.i(0, "When hyperparameter = " + std::to_string(rho[iteration]) + ",");

                            fam_flag_temp = fam_flag;
                            fam_temp = rho[iteration] * fam + (1 - rho[iteration]) * envir_scaled_diag * fam * envir_scaled_diag;

                            std::string vgEstMethod = options["VgEstMethod"];
                            if (vgEstMethod == "HE") {
                                varianceGeneticGrid[iteration] = HE::regress(fam_temp, phenoVec, fam_flag_temp, pvalue_temp[iteration]);
                                fam_flag_vec[iteration] = fam_flag_temp;

                            } else if (vgEstMethod == "MCREML") {
                                // for now, the MCREML will not be adopted for estimating variance components in the G+G*E 2df test
                                LOGGER.e(0, "Unknown method to estimate the Vg");
                            } else if (vgEstMethod == "REML") {
                                varianceGeneticGrid[iteration] = sp_reml_2df(fam_temp, phenoVec, fam_flag_temp, rho[iteration], log_likelihood_temp[iteration]);
                                fam_flag_vec[iteration] = fam_flag_temp;
                            } else {
                                LOGGER.e(0, "Unknown method to estimate the Vg");
                            }
                        }

                        std::string vgEstMethod = options["VgEstMethod"];
                        if (vgEstMethod == "HE") {
                            std::cout << std::endl;
                            for (int iteration = 0; iteration < grid_size; iteration++) {
                                LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(varianceGeneticGrid[iteration]) + ", " + "P = " + std::to_string(pvalue_temp[iteration]));
                            }
                            std::cout << std::endl;

                            optimal_iter = std::min_element(pvalue_temp.begin(), pvalue_temp.end()) - pvalue_temp.begin();
                            optimal_rho = rho[optimal_iter];
                            LOGGER.i(0, "The hyperparameter with the smallest p value is the optimal hyperparameter.");
                        } else if (vgEstMethod == "REML") {
                            std::cout << std::endl;
                            for (int iteration = 0; iteration < grid_size; iteration++) {
                                LOGGER.i(0, "Hyperparameter = " + std::to_string(rho[iteration]) + ", " + "Vg = " + std::to_string(varianceGeneticGrid[iteration]) + ", " + "logL = " + std::to_string(log_likelihood_temp[iteration]));
                            }
                            std::cout << std::endl;

                            optimal_iter = std::max_element(log_likelihood_temp.begin(), log_likelihood_temp.end()) - log_likelihood_temp.begin();
                            optimal_rho = rho[optimal_iter];
                            LOGGER.i(0, "The hyperparameter with the largest log likelihood is the optimal hyperparameter.");
                        }
                    }

                    // update fam_flag , fam , varianceGenetic
                    LOGGER.i(0, "The optimal hyperparameter is " + std::to_string(optimal_rho));
                    fam_flag = fam_flag_vec[optimal_iter];
                    fam = optimal_rho * fam + (1 - optimal_rho) * envir_scaled_diag * fam * envir_scaled_diag;
                    varianceGenetic = varianceGeneticGrid[optimal_iter];
                    LOGGER.i(0, "The optimal Vg is " + std::to_string(varianceGenetic));

                    std::ofstream o_optimal_rho;
                    if (options.find("optimal-rho") != options.end()) {
                        o_optimal_rho.open(options["out"] + ".optimalrho");
                        o_optimal_rho << optimal_rho << std::endl;
                        o_optimal_rho.close();
                    }
                } else {
                    LOGGER.i(0, "Estimating the genetic variance (Vg) by " + mtdString[options["VgEstMethod"]] + "...");
                    LOGGER.ts("HE");
                    if (options["rel_only"] == "yes") {
                        LOGGER.i(0, "Using related pairs only.");
                        for (int k = 0; k < fam.outerSize(); ++k) {
                            for (SpMat::InnerIterator it(fam, k); it; ++it) {
                                if (it.row() < it.col()) {
                                    relatednessValues.push_back(it.value());
                                    phenotypeProducts.push_back(phenoVec[it.row()] * phenoVec[it.col()]);
                                }
                            }
                        }

                        varianceGenetic = HE::regress(phenotypeProducts, relatednessValues, fam_flag);
                    } else {
                        std::string vgEstMethod = options["VgEstMethod"];
                        if (vgEstMethod == "HE") {
                            varianceGenetic = HE::regress(fam, phenoVec, fam_flag);
                        } else if (vgEstMethod == "MCREML") {
                            varianceGenetic = MCREML(fam, phenoVec, fam_flag);
                        } else if (vgEstMethod == "REML") {
                            varianceGenetic = spREML(fam, phenoVec, fam_flag);
                        } else {
                            LOGGER.e(0, "Unknown method to estimate the Vg");
                        }
                    }
                }
                if (options.find("force_gwa") != options.end()) {
                    if (!fam_flag) {
                        LOGGER.w(0, " Forcing the program to run fastGWA MLM");
                    }
                    fam_flag = true;
                }

                if (fam_flag) {
                    varianceResidual = variancePhenotypic - varianceGenetic;
                    if (varianceGenetic < 0 && options.find("force_gwa") == options.end()) {
                        LOGGER.w(0, "Constraining Vg to 0.");
                        fam_flag = false;
                    } else if (varianceGenetic > variancePhenotypic && fam_flag) {
                        if (options.find("no_constrain") != options.end()) {
                            LOGGER.w(0, "Vg is larger than Vp");
                        } else {
                            varianceGenetic = 0.99 * variancePhenotypic;
                            LOGGER.w(0, "Constraining Vg to 0.99 * Vp: " + std::to_string(varianceGenetic) + ".");
                        }
                    }
                }
                if (options["VgEstMethod"] == "REML") {
                    LOGGER << "fastGWA-REML runtime: ";
                } else if (options["VgEstMethod"] == "HE") {
                    LOGGER << "HE regression runtime: ";
                }
                LOGGER << LOGGER.tp("HE") << " sec." << std::endl;
            }
            if (!fam_flag) {
                LOGGER.w(0, "the estimate of Vg is not statistically significant (i.e., p > 0.05). "
                            "This is likely because the number of closely related individuals in the sample is not large enough. "
                            "\nIn this case, the program will use linear regression for association test.");

                fam.resize(0, 0);
                inverseVariance.resize(0, 0);
                if (options.find("save_inv") != options.end()) {
                    std::ofstream inv_id((options["out"] + ".grm.id").c_str());
                    if (!inv_id) LOGGER.e(0, "failed to write to " + options["out"] + ".grm.id");
                    inv_id << "--fastGWA" << std::endl;
                    inv_id.close();
                }
                goto saveRes;
            }

            if (!bGrammar) {
                // ordinary inverse way.
                inverseFAM(fam, varianceGenetic, varianceResidual);
                if (options.find("save_inv") != options.end()) {
                    LOGGER.i(0, "Saving the inverse of V matrix for further analysis, to be used by --load-inv for further analysis");
                    std::ofstream inv_id((options["out"] + ".grm.id").c_str());
                    if (!inv_id) LOGGER.e(0, "failed to write to " + options["out"] + ".grm.id");
                    for (const std::string& id : remain_ids_fam) {
                        inv_id << id << std::endl;
                    }

                    FILE* inv_out = fopen((options["out"] + ".grm.inv").c_str(), "wb");
                    if (inv_out == nullptr) {
                        LOGGER.e(0, "failed to write to [" + options["out"] + ".grm.inv]");
                    }
                    InvItem item;
                    for (int k = 0; k < inverseVariance.outerSize(); ++k) {
                        for (SpMat::InnerIterator it(inverseVariance, k); it; ++it) {
                            item.row = it.row();
                            item.col = it.col();
                            item.val = it.value();
                            if (fwrite(&item, sizeof(item), 1, inv_out) != 1) {
                                LOGGER.e(0, "failed to write to [" + options["out"] + ".grm.inv]");
                            }
                        }
                    }
                    fclose(inv_out);

                    LOGGER.i(0, "The inverse of V matrix has been saved to [" + options["out"] + ".grm.inv]");
                }
            } else {
                if (has_envir) {
                    SpMat eye(fam.rows(), fam.cols());
                    eye.setIdentity();
                    fam *= varianceGenetic;
                    fam += eye * varianceResidual;
                    LOGGER.ts("tuning");
                    solver.compute(fam);
                    if (solver.info() != Eigen::Success) {
                        LOGGER.e(0, "the V matrix is not invertible.");
                    }
                    inverseVariancePhenotype = solver.solve(phenoVec);
                } else {
                    // grammar approx.
                    grammar(fam, varianceGenetic, varianceResidual);
                }
            }
        } else {
            // use saved inv
            std::string id_file = options["inv_file"] + ".grm.id";
            std::ifstream h_id(id_file.c_str());
            if (!h_id) {
                LOGGER.e(0, "can't read file [" + id_file + "].");
            }
            std::string line;
            uint32_t cur_index = 0;
            std::getline(h_id, line);
            if (line == "--fastGWA") {
                fam_flag = false;
                LOGGER.w(0, "The estimate of Vg is not statistically significant (i.e., p > 0.05). "
                            "This is likely because the number of relatives is not large enough. "
                            "\nPerforming simple regression via removing --grm-sparse instead...");

                fam.resize(0, 0);
                inverseVariance.resize(0, 0);
                return;
            }
            // go to the original position
            h_id.clear();
            h_id.seekg(0);
            while (std::getline(h_id, line)) {
                if (line != remain_ids_fam[cur_index]) {
                    LOGGER.e(0, "sample IDs are not same from line " + std::to_string(cur_index + 1) + " in [" + id_file + "].");
                }
                cur_index++;
            }
            h_id.close();
            if (cur_index == remain_ids_fam.size()) {
                LOGGER.i(0, std::to_string(cur_index) + " samples are confirmed to be identical in V inverse [" + id_file + "].");
            } else {
                LOGGER.e(0, "the file is empty or lines are not consistent in inverse V [" + id_file + "].");
            }

            inverseVariance.resize(phenoVec.size(), phenoVec.size());
            std::string in_name = options["inv_file"] + ".grm.inv";
            LOGGER.i(0, "Loading the inverse of V martrix from " + in_name + "...");
            LOGGER.ts("LOAD_INV");
            FILE* in_file = fopen(in_name.c_str(), "rb");
            if (!in_file) {
                LOGGER.e(0, "can't open the file.");
            }
            fseek(in_file, 0L, SEEK_END);
            size_t file_size = ftell(in_file);
            rewind(in_file);

            InvItem item;
            size_t cur_pos = 0;
            while (cur_pos < file_size) {
                if (fread(&item, sizeof(item), 1, in_file) == 1) {
                    inverseVariance.insert(item.row, item.col) = item.val;
                    cur_pos += sizeof(item);
                } else {
                    LOGGER.e(0, "can't read file in pos: " + std::to_string(cur_pos));
                }
            }
            fclose(in_file);

            inverseVariance.finalize();
            inverseVariance.makeCompressed();
            LOGGER.i(0, "Inverse of V matrix loaded in " + std::to_string(LOGGER.tp("LOAD_INV")) + " seconds.");
        }
    }

    varianceResidualSaved = varianceResidual;

saveRes:
    if (options.find("model_only") != options.end()) {
        LOGGER << "Saving fastGWA model information..." << std::endl;
        std::string id_file = options["out"] + ".mdl.id";
        std::ofstream inv_id(id_file.c_str());
        if (!inv_id) LOGGER.e(0, "failed to write " + options["out"] + ".grm.id");
        std::vector<std::string> model_ids = pheno->get_id(0, num_indi - 1, "\t");
        for (auto& t_id : model_ids) {
            inv_id << t_id << "\n";
        }
        inv_id.close();
        LOGGER << "Sample information has been saved to [" << id_file << "]." << std::endl;

        MDLHeader header;
        header.magic[0] = 'f';
        header.magic[1] = 'G';
        header.magic[2] = 'W';
        header.magic[3] = 'A';
        header.magic[4] = '\0';
        header.num_indi = num_indi;
        header.fam_flag = fam_flag;
        header.isGrammar = bGrammar;
        header.pheno_vec_start = 512;
        header.covarFlag = covarFlag;
        header.covar_vec_start = header.pheno_vec_start + header.num_indi * 8;
        header.covar_vec_cols = this->covar.cols();
        uint64_t covar_size = header.covar_vec_cols * header.num_indi * 8;
        header.has_envir = has_envir;
        header.envir_vec_start = header.covar_vec_start + covar_size + (header.covarFlag ? covar_size : 0);
        header.inverseVarianceStart = header.envir_vec_start + (header.has_envir ? header.num_indi * 8 : 0);
        if (header.fam_flag & (!header.isGrammar)) header.inverseVarianceItems = inverseVariance.nonZeros();
        header.grammarGamma = grammarGamma;
        header.varianceResidualSaved = varianceResidualSaved;

        std::string bin_file = options["out"] + ".mdl.bin";
        FILE* obin = fopen(bin_file.c_str(), "wb");
        if (!obin) {
            LOGGER.e(0, "can't open " + bin_file + " to write.");
        }

        if (fwrite(&header, sizeof(header), 1, obin) != 1) {
            LOGGER.e(0, "can't write headers to " + bin_file + ".");
        }

        fseek(obin, header.pheno_vec_start, SEEK_SET);
        if (header.has_envir) {
            if (fwrite(inverseVariancePhenotype.data(), sizeof(double), header.num_indi, obin) != header.num_indi) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        } else if (fam_flag && header.isGrammar) {
            if (fwrite(inverseVariancePhenotypeScaled.data(), sizeof(double), header.num_indi, obin) != header.num_indi) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        } else {
            if (fwrite(this->phenoVec.data(), sizeof(double), header.num_indi, obin) != header.num_indi) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        }

        uint64_t num_covar_elements = (uint64_t)header.num_indi * header.covar_vec_cols;
        fseek(obin, header.covar_vec_start, SEEK_SET);
        if (fwrite(this->covar.data(), sizeof(double), num_covar_elements, obin) != num_covar_elements) {
            LOGGER.e(0, "can't write covariates to " + bin_file + ".");
        }

        if (header.covarFlag) {
            if (fwrite(this->covariatePseudoInverse.data(), sizeof(double), num_covar_elements, obin) != num_covar_elements) {
                LOGGER.e(0, "can't write covariates to " + bin_file + ".");
            }
        }

        fseek(obin, header.envir_vec_start, SEEK_SET);
        if (header.has_envir) {
            if (fwrite(envir_vec_scaled.data(), sizeof(double), header.num_indi, obin) != header.num_indi) {
                LOGGER.e(0, "can't write phenotype data to " + bin_file + ".");
            }
        }

        fseek(obin, header.inverseVarianceStart, SEEK_SET);
        if (header.fam_flag && (!header.isGrammar)) {
            InvItem item;
            for (int k = 0; k < inverseVariance.outerSize(); ++k) {
                for (SpMat::InnerIterator it(inverseVariance, k); it; ++it) {
                    item.row = it.row();
                    item.col = it.col();
                    item.val = it.value();
                    if (fwrite(&item, sizeof(item), 1, obin) != 1) {
                        LOGGER.e(0, "can't write V inverse to " + bin_file + ".");
                    }
                }
            }
        }
        fclose(obin);
        LOGGER << "Model has been saved to [" << bin_file << "]." << std::endl;
    }
}

FastFAM::~FastFAM() {
    delete pheno;
    delete marker;
    delete geno;
}

void FastFAM::makeIH(Eigen::MatrixXd& covariate_matrix) {
    Eigen::MatrixXd ctc = covariate_matrix.transpose() * covariate_matrix;
    Eigen::FullPivLU<Eigen::MatrixXd> lu(ctc);
    if (lu.rank() < ctc.rows()) {
        LOGGER.w(0, "Highly correlated columns are found in the covariate matrix. The results are still reliable in most cases.");
    }
    covar = covariate_matrix;

    covariatePseudoInverse = lu.solve(covariate_matrix.transpose());
}

void FastFAM::conditionCovarBinReg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno) {
    auto* Hy = new double[num_indi];
    const char nT = 'N';
    const double a1 = 1.0;
    const double a2 = -1.0;
    const double b1 = 0;
    const double b2 = 1.0;
    const int incr = 1;
#if GCTA_CPU_x86
    dgemv(&nT, &num_covar, &numi_indi, &a1, covariatePseudoInverse.data(), &num_covar, adjusted_pheno.data(), &incr, &b1, Hy, &incr);
    dgemv(&nT, &numi_indi, &num_covar, &a2, covar.data(), &numi_indi, Hy, &incr, &b2, adjusted_pheno.data(), &incr);
#else
    dgemv_(&nT, &num_covar, &numi_indi, &a1, covariatePseudoInverse.data(), &num_covar, adjusted_pheno.data(), &incr, &b1, Hy, &incr);
    dgemv_(&nT, &numi_indi, &num_covar, &a2, covar.data(), &numi_indi, Hy, &incr, &b2, adjusted_pheno.data(), &incr);
#endif
    delete[] Hy;
}

void FastFAM::conditionCovarReg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno) {

    if (covarFlag) {
        adjusted_pheno = adjusted_pheno - covar * (covariatePseudoInverse * adjusted_pheno);
    }
}

void generateRandom(Eigen::Ref<Eigen::MatrixXd> mat) {
    uint64_t row = mat.rows();
    uint64_t col = mat.cols();

    boost::mt19937 rng(std::chrono::system_clock::now().time_since_epoch().count() + 77);
    boost::variate_generator<boost::mt19937&, boost::normal_distribution<>>
        randn(rng, boost::normal_distribution<>(0.0, 1.0));
    for (std::size_t i = 0; i < col; i++) {
        for (std::size_t j = 0; j < row; j++) {
            mat(j, i) = randn();
        }
    }
}

void FastFAM::genRandY(uint64_t* genobuf, int marker_count) {
    Eigen::MatrixXd genotype_matrix(num_indi, marker_count);
    double* ptr = genotype_matrix.data();
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        geno->makeMarkerX(genobuf, i, ptr + i * num_indi, true, true);
    }

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < mcTrails; i++) {
        rand_y.col(i) += genotype_matrix * rand_beta.block(finished_rand_marker, i, marker_count, 1);
    }

    finished_rand_marker += marker_count;
}

void FastFAM::estBeta(uint64_t* genobuf, int marker_count) {
    Eigen::MatrixXd genotype_matrix(num_indi, marker_count);
    double* ptr = genotype_matrix.data();
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        geno->makeMarkerX(genobuf, i, ptr + i * num_indi, true, true);
    }

    phenoEstBeta.block(finished_rand_marker, 0, marker_count, 1) = genotype_matrix.transpose() * remlInverseVariancePhenotype;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < mcTrails; i++) {
        randEstBeta.block(finished_rand_marker, i, marker_count, 1) = genotype_matrix.transpose() * randomInverseVariancePhenotype.col(i);
    }

    finished_rand_marker += marker_count;
}
// MCREML
double FastFAM::fitREML(double logdet, const SpMat& fam, const Eigen::VectorXd& pheno_values) {
    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    uint32_t sampleCount = fam.cols();
    double det = exp(logdet);
    double sqrt_det = sqrt(det);

    // solve the covariance matrix
    SpMat covariance_matrix = fam + det * eye;
    Eigen::SimplicialLDLT<SpMat> ldlt_solver;
    ldlt_solver.compute(covariance_matrix);
    if (ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    std::vector<uint32_t> marker_index = marker->get_extract_index();
    uint32_t markerCount = marker_index.size();

    finished_rand_marker = 0;
    std::vector<std::function<void(uint64_t*, int)>> callBacks;
    if (!geno->filterMAF()) {
        callBacks.emplace_back(std::bind(&Geno::freq64, geno, std::placeholders::_1, std::placeholders::_2));
    }
    callBacks.emplace_back(std::bind(&FastFAM::genRandY, this, std::placeholders::_1, std::placeholders::_2));
    geno->loop_64block(marker_index, callBacks, true);

    Eigen::VectorXd sum_e2_rand(mcTrails); // sum e rand ^ 2
    double det2 = det * det;
    #pragma omp parallel for
    for (int i = 0; i < mcTrails; i++) {
        rand_y.col(i) = rand_y.col(i) + sqrt_det * rand_e.col(i);
        randomInverseVariancePhenotype.col(i) = ldlt_solver.solve(rand_y.col(i));
        sum_e2_rand(i) = det2 * (randomInverseVariancePhenotype.col(i).squaredNorm());
    }

    LOGGER << "solve VinvY" << std::endl;
    remlInverseVariancePhenotype = ldlt_solver.solve(pheno_values);
    double sum_e2 = det2 * (remlInverseVariancePhenotype.squaredNorm());

    finished_rand_marker = 0;
    std::vector<std::function<void(uint64_t*, int)>> callBacks2;
    if (!geno->filterMAF()) {
        callBacks2.emplace_back(std::bind(&Geno::freq64, geno, std::placeholders::_1, std::placeholders::_2));
    }
    callBacks2.emplace_back(std::bind(&FastFAM::estBeta, this, std::placeholders::_1, std::placeholders::_2));
    geno->loop_64block(marker_index, callBacks2, true);

    LOGGER << "sum of betas" << std::endl;

    Eigen::VectorXd sum_beta2_rand(mcTrails);
    double invm2 = 1.0 / markerCount / markerCount;
    #pragma omp parallel for
    for (int i = 0; i < mcTrails; i++) {
        sum_beta2_rand(i) = invm2 * randEstBeta.col(i).squaredNorm();
    }

    // sum beta 2
    LOGGER << "Get the sum of betas" << std::endl;
    double sum_beta2 = invm2 * phenoEstBeta.squaredNorm();

    double objective = log((sum_beta2 / sum_e2) / (sum_beta2_rand.sum() / sum_e2_rand.sum()));
    return objective;
}

double FastFAM::MCREML(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig) {
    uint64_t sampleCount = pheno_values.size();
    uint64_t markerCount = marker->get_extract_index().size();
    // get random vectors
    mcTrails = 4e9 / sampleCount;
    mcTrails = mcTrails > 15 ? 15 : mcTrails;
    mcTrails = mcTrails < 3 ? 3 : mcTrails;

    rand_y.resize(sampleCount, mcTrails);
    rand_y.setZero();

    rand_beta.resize(markerCount, mcTrails);
    rand_e.resize(sampleCount, mcTrails);
    generateRandom(rand_beta);
    rand_beta = rand_beta.array() * sqrt(1.0 / markerCount);

    generateRandom(rand_e);

    randomInverseVariancePhenotype.resize(sampleCount, mcTrails);
    remlInverseVariancePhenotype.resize(sampleCount);

    phenoEstBeta.resize(markerCount, mcTrails);
    randEstBeta.resize(markerCount, mcTrails);

    double hsq1 = 0.25;
    double logdet1 = log((1 - hsq1) / hsq1);
    LOGGER << "Fitting MCREML, logdet: " << logdet1 << " h2: " << hsq1 << std::endl;
    double f1 = fitREML(logdet1, fam, pheno_values);

    double hsq2;
    if (f1 < 0) {
        hsq2 = 0.125;
    } else {
        hsq2 = 0.50;
    }
    double logdet2 = log((1 - hsq2) / hsq2);
    LOGGER << "Fitting MCREML, logdet: " << logdet2 << " h2: " << hsq2 << std::endl;
    double f2 = fitREML(logdet2, fam, pheno_values);

    double prev2_logdet = logdet1, prev_logdet = logdet2;
    double prev2_f = f1, prev_f = f2;
    double objective, logdet;
    for (int i = 0; i < 5; i++) {
        logdet = (prev2_logdet * prev_f - prev_logdet * prev2_f) / (prev_f - prev2_f);
        if (std::abs(logdet - prev_logdet) < 0.01) {
            break;
        }
        LOGGER << "Fitting MCREML, logdet: " << logdet << std::endl;
        objective = fitREML(logdet, fam, pheno_values);
        prev2_logdet = prev_logdet;
        prev_logdet = logdet;
        prev2_f = prev_f;
        prev_f = objective;
    }

    double h2 = pheno_values.dot(remlInverseVariancePhenotype) / sampleCount;
    LOGGER << "  Vg = " << h2 << std::endl;
    isSig = true;
    return h2;
}

void FastFAM::logLREML(const Eigen::Ref<const Eigen::VectorXd> pheno_values, const std::vector<double>& varcomp, double& logL, double* Hinv) {
    int n_comp = varcomp.size();
    int sampleCount = components[0].cols();

    SpMat covariance_matrix(sampleCount, sampleCount);
    for (int j = 0; j < n_comp; j++) {
        covariance_matrix += varcomp[j] * components[j];
    }

    Eigen::SimplicialLDLT<SpMat> v_ldlt_solver;
    v_ldlt_solver.compute(covariance_matrix);
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    Eigen::VectorXd diagonal = v_ldlt_solver.vectorD();
    double logdet_v = diagonal.array().log().sum();

    Eigen::MatrixXd solvedCovariates = v_ldlt_solver.solve(covar); // n*c

    Eigen::MatrixXd XtViX = covar.transpose() * solvedCovariates; // c*c
    INVmethod method = INVmethod::INV_FQR;
    double logdet_xt_vi_x;
    int rank;
    if (!SquareMatrixInverse(XtViX, logdet_xt_vi_x, rank, method)) {
        LOGGER.e(0, "the XtViX matrix is not invertible.");
    }

    Eigen::MatrixXd b_proj_t = solvedCovariates * XtViX;      // n*c
    Eigen::VectorXd b2 = b_proj_t.transpose() * pheno_values; // c*1
    Eigen::VectorXd resi = pheno_values - covar * b2;         // n*1
    Eigen::VectorXd Py = v_ldlt_solver.solve(resi);

    logL = -0.5 * (logdet_v + logdet_xt_vi_x + pheno_values.dot(Py));

    if (Hinv) {
        Eigen::MatrixXd APy(sampleCount, n_comp);
        for (int i = 0; i < n_comp; i++) {
            APy.col(i) = components[i] * Py;
        }

        Eigen::MatrixXd Hi(n_comp, n_comp);
        for (int i = 0; i < n_comp; i++) {
            Eigen::VectorXd cur_a_py = APy.col(i);
            Eigen::VectorXd cvec = v_ldlt_solver.solve(cur_a_py) - solvedCovariates * (b_proj_t.transpose() * cur_a_py);
            Hi(i, i) = 0.5 * cur_a_py.dot(cvec);
            for (int j = 0; j < i; j++) {
                Hi(j, i) = 0.5 * APy.col(j).dot(cvec);
                Hi(i, j) = Hi(j, i);
            }
        }
        INVmethod mtd_hi = INVmethod::INV_FQR;
        double logdet_hi;
        int hi_rank;
        if (!SquareMatrixInverse(Hi, logdet_hi, hi_rank, mtd_hi)) {
            LOGGER.e(0, "the Hi matrix is not invertible.");
        }
        memcpy(Hinv, Hi.data(), n_comp * n_comp * sizeof(double));
    }
}

double FastFAM::spREML(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig) {
    int n_comp = 2;

    int sampleCount = pheno_values.size();
    int n_covar = covar.cols();

    components.resize(2);
    components[0] = fam;
    components[1].resize(sampleCount, sampleCount);
    components[1].setIdentity();

    double variancePhenotypic = pheno_values.array().square().sum() / (sampleCount - 1);

    std::vector<int> trails = {101, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16};
    double maxVarianceGenetic = variancePhenotypic * options_d["h2_limit"];
    double start = 0;
    double end = maxVarianceGenetic;
    double end_log_likelihood = 0;
    std::vector<bool> bEndNAN(trails.size());
    std::vector<double> starts(trails.size());
    std::vector<double> ends(trails.size());
    std::vector<double> steps(trails.size());

    bool b_reml = false;
    std::ofstream out;
    if (options.find("reml_detail") != options.end()) {
        b_reml = true;
        out.open(options["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "failed to open the " + options["out"] + ".reml");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    for (std::size_t iter = 0; iter < trails.size(); iter++) {
        int n_trails = trails[iter];
        double step = (end - start) / (n_trails - 1);
        std::vector<double> varcomps(n_trails);
        std::vector<double> logLs(n_trails);

        #pragma omp parallel for
        for (int i = 0; i < n_trails; i++) {
            std::vector<double> varcomp(n_comp);
            varcomp[0] = start + i * step;
            varcomp[1] = variancePhenotypic - varcomp[0];
            double logL;
            logLREML(pheno_values, varcomp, logL);
            varcomps[i] = varcomp[0];
            logLs[i] = logL;
        }

        double max_log_likelihood = -1e300;
        double max_varcomp = 0;

        int max_index = 0;
        for (int i = 0; i < n_trails; i++) {
            double logL = logLs[i];
            if (logL > max_log_likelihood) {
                max_log_likelihood = logL;
                max_varcomp = varcomps[i];
                max_index = i;
            }
        }
        if (max_index == 0) {
            start = varcomps[max_index];
            end = varcomps[max_index + 1];
            end_log_likelihood = logLs[max_index + 1];
        } else if (max_index == n_trails - 1) {
            start = varcomps[max_index - 1];
            end = varcomps[max_index];
            end_log_likelihood = logLs[max_index];
        } else {
            start = varcomps[max_index - 1];
            end = varcomps[max_index + 1];
            end_log_likelihood = logLs[max_index + 1];
        }

        if (b_reml) {
            for (std::size_t i = 0; i < logLs.size(); i++) {
                out << i << "\t" << logLs[i] << "\t" << varcomps[i] << "\t" << variancePhenotypic - varcomps[i] << std::endl;
            }
            out << "----------------------------" << std::endl;
        }

        if (!std::isfinite(end_log_likelihood)) {
            bEndNAN[iter] = true;
        } else {
            bEndNAN[iter] = false;
        }
        starts[iter] = start;
        ends[iter] = end;
        steps[iter] = step;

        LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
               << ". Vg: " << max_varcomp
               << ", searching range: " << start << " to " << end << std::endl;
    }

    if (b_reml) {
        out.close();
    }

    double varianceGenetic = (start + end) / 2.0;
    double varianceResidual = variancePhenotypic - varianceGenetic;

    if (b_reml) {
        LOGGER << "\n"
               << "Upper boundary detail: " << std::endl;
        LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
        LOGGER << std::boolalpha;
        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            LOGGER << "  " << iter << "\t" << steps[iter] << "\t" << starts[iter] << "\t" << ends[iter] << "\t" << bEndNAN[iter] << std::endl;
        }
        LOGGER << std::endl;
    }

    if (bEndNAN[0] && varianceResidual < 0) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variancePhenotypic << std::setprecision(ss) << std::endl;
        LOGGER.e(0, "fastGWA-REML can't converge.");
    }

    if (maxVarianceGenetic - end <= 1e-10) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variancePhenotypic << std::setprecision(ss) << std::endl;

        LOGGER.e(0, "fastGWA-REML can't converge – hit the upper limit!");
    }

    LOGGER << "fastGWA-REML converged." << std::endl;

    double logL;
    Eigen::MatrixXd Hinv(n_comp, n_comp);
    std::vector<double> varcomp(n_comp);
    varcomp[0] = varianceGenetic;
    varcomp[1] = varianceResidual;
    logLREML(pheno_values, varcomp, logL, Hinv.data());

    LOGGER << "logL: " << logL << std::endl;

    LOGGER << "Sampling variance/covariance of the estimates of Vg and Ve:" << std::endl;
    LOGGER << Hinv << std::endl;

    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg" << "\t" << varcomp[0] << "\t" << sqrt(Hinv(0, 0)) << std::endl;
    LOGGER << "Ve" << "\t" << varcomp[1] << "\t" << sqrt(Hinv(1, 1)) << std::endl;
    LOGGER << "Vp" << "\t" << variancePhenotypic << std::endl;

    for (int i = 0; i < n_comp; i++) {
        components[i].resize(0, 0);
    }
    components.resize(0);

    double zsq = varianceGenetic * varianceGenetic / Hinv(0, 0);
    double p_value = StatLib::pchisqd1(zsq);

    LOGGER << "\nHeritability = " << varianceGenetic / variancePhenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        isSig = false;
    } else {
        isSig = true;
    }

    return varianceGenetic;
}

double FastFAM::sp_reml_2df(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig, const double rho, double& logLikelihood) {
    int n_comp = 2;

    int sampleCount = pheno_values.size();
    int n_covar = covar.cols();

    components.resize(2);
    components[0] = fam;
    components[1].resize(sampleCount, sampleCount);
    components[1].setIdentity();

    double variancePhenotypic = pheno_values.array().square().sum() / (sampleCount - 1);

    std::vector<int> trails = {101, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16, 16};
    double maxVarianceGenetic = variancePhenotypic * options_d["h2_limit"];
    double start = 0;
    double end = maxVarianceGenetic;
    double end_log_likelihood = 0;
    std::vector<bool> bEndNAN(trails.size());
    std::vector<double> starts(trails.size());
    std::vector<double> ends(trails.size());
    std::vector<double> steps(trails.size());

    bool b_reml = false;
    std::ofstream out;
    if (options.find("reml_detail") != options.end()) {
        b_reml = true;
        out.open(options["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "Error to open the " + options["out"] + ".reml");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    for (std::size_t iter = 0; iter < trails.size(); iter++) {
        int n_trails = trails[iter];
        double step = (end - start) / (n_trails - 1);
        std::vector<double> varcomps(n_trails);
        std::vector<double> logLs(n_trails);

        #pragma omp parallel for
        for (int i = 0; i < n_trails; i++) {
            std::vector<double> varcomp(n_comp);
            varcomp[0] = start + i * step;
            varcomp[1] = variancePhenotypic - varcomp[0];
            double logL;
            logLREML(pheno_values, varcomp, logL);
            varcomps[i] = varcomp[0];
            logLs[i] = logL;
        }

        double max_log_likelihood = -1e300;
        double max_varcomp = 0;

        int max_index = 0;
        for (int i = 0; i < n_trails; i++) {
            double logL = logLs[i];
            if (logL > max_log_likelihood) {
                max_log_likelihood = logL;
                max_varcomp = varcomps[i];
                max_index = i;
            }
        }
        if (max_index == 0) {
            start = varcomps[max_index];
            end = varcomps[max_index + 1];
            end_log_likelihood = logLs[max_index + 1];
        } else if (max_index == n_trails - 1) {
            start = varcomps[max_index - 1];
            end = varcomps[max_index];
            end_log_likelihood = logLs[max_index];
        } else {
            start = varcomps[max_index - 1];
            end = varcomps[max_index + 1];
            end_log_likelihood = logLs[max_index + 1];
        }

        if (b_reml) {
            for (std::size_t i = 0; i < logLs.size(); i++) {
                out << i << "\t" << logLs[i] << "\t" << varcomps[i] << "\t" << variancePhenotypic - varcomps[i] << std::endl;
            }
            out << "----------------------------" << std::endl;
        }

        if (!std::isfinite(end_log_likelihood)) {
            bEndNAN[iter] = true;
        } else {
            bEndNAN[iter] = false;
        }
        starts[iter] = start;
        ends[iter] = end;
        steps[iter] = step;

        LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
               << ". Vg: " << max_varcomp
               << ", searching range: " << start << " to " << end << std::endl;
    }

    if (b_reml) {
        out.close();
    }

    double varianceGenetic = (start + end) / 2.0;
    double varianceResidual = variancePhenotypic - varianceGenetic;

    if (b_reml) {
        LOGGER << "\n"
               << "Up boundary detail: " << std::endl;
        LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
        LOGGER << std::boolalpha;
        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            LOGGER << "  " << iter << "\t" << steps[iter] << "\t" << starts[iter] << "\t" << ends[iter] << "\t" << bEndNAN[iter] << std::endl;
        }
        LOGGER << std::endl;
    }

    if (bEndNAN[0] && varianceResidual < 0) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variancePhenotypic << std::setprecision(ss) << std::endl;
        LOGGER.e(0, "fastGWA-REML can't converge.");
    }

    if (maxVarianceGenetic - end <= 1e-10) {
        std::streamsize ss = std::cout.precision();
        LOGGER << "Best guess Vg "
               << std::setprecision(std::numeric_limits<double>::digits10)
               << "range: " << start << " to " << end
               << ", Vp: " << variancePhenotypic << std::setprecision(ss) << std::endl;

        LOGGER.e(0, "fastGWA-REML can't converge, hit upper limit!");
    }

    LOGGER << "fastGWA-REML converged." << std::endl;

    double logL;
    Eigen::MatrixXd Hinv(n_comp, n_comp);
    std::vector<double> varcomp(n_comp);
    varcomp[0] = varianceGenetic;
    varcomp[1] = varianceResidual;
    logLREML(pheno_values, varcomp, logL, Hinv.data());

    LOGGER << "logL: " << logL << std::endl;

    logLikelihood = logL;

    LOGGER << "Sampling variance/covariance of the estimates of Vg and Ve:" << std::endl;
    LOGGER << Hinv << std::endl;

    LOGGER << "\nSource\tVariance\tSE" << std::endl;
    LOGGER << "Vg" << "\t" << varcomp[0] << "\t" << sqrt(Hinv(0, 0)) << std::endl;
    LOGGER << "Ve" << "\t" << varcomp[1] << "\t" << sqrt(Hinv(1, 1)) << std::endl;
    LOGGER << "Vp" << "\t" << variancePhenotypic << std::endl;

    for (int i = 0; i < n_comp; i++) {
        components[i].resize(0, 0);
    }
    components.resize(0);

    double zsq = varianceGenetic * varianceGenetic / Hinv(0, 0);
    double p_value = StatLib::pchisqd1(zsq);

    LOGGER << "\nHeritability = " << varianceGenetic / variancePhenotypic << " (Pval = " << p_value << ")" << std::endl;

    if (p_value > 0.05) {
        isSig = false;
    } else {
        isSig = true;
    }

    return varianceGenetic;
}

void FastFAM::grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    int nMarker = markerIndex.size();
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < nMarker; i++) {
        int index_cur_marker = num_grammar_markers + i;
        item.valid = false;
        item.extractedMarkerIndex = markerIndex[i];
        geno->getGenoDouble(genobuf, i, &item);
        bValids[index_cur_marker] = item.valid;
        if (item.valid) {
            Eigen::Map<Eigen::VectorXd> curGeno(item.geno.data(), num_indi);
            conditionCovarReg(curGeno);
            Eigen::VectorXd inverseVarianceGenotype = solver.solve(curGeno);
            double genotypeInverseVarianceGenotype = curGeno.dot(inverseVarianceGenotype);
            double genotypeInverseVariancePhenotype = curGeno.dot(inverseVariancePhenotype);
            double chisq_statistic = genotypeInverseVariancePhenotype * genotypeInverseVariancePhenotype / genotypeInverseVarianceGenotype;

            v_chisq[index_cur_marker] = chisq_statistic;

            if (chisq_statistic < 5) {
                double genotypeSquaredNorm = curGeno.dot(curGeno);
                double grammarGammaSum = genotypeInverseVarianceGenotype / genotypeSquaredNorm;
                grammarGammaEstimates[index_cur_marker] = grammarGammaSum;
            } else {
                bValids[index_cur_marker] = false;
            }
        }
    }
    num_grammar_markers += nMarker;
}

void FastFAM::grammar(SpMat& fam, double varianceGenetic, double varianceResidual) {
    int num_marker_rand = 2000; // 1000 -> 2000, longda
    int soft_cap = 1000;        // a soft cap to stop the grammar-gamma approx, longda

    LOGGER.i(0, "\nTuning parameters using " + std::to_string(num_marker_rand) + " null SNPs...");

    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    fam *= varianceGenetic;
    fam += eye * varianceResidual;

    LOGGER.ts("tuning");
    solver.compute(fam);
    if (solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }
    inverseVariancePhenotype = solver.solve(phenoVec);

    // get 1000 random SNPs
    auto total_markers_index = marker->get_extract_index_autosome();
    const int numExtractedMarkers = static_cast<int>(total_markers_index.size());
    if (numExtractedMarkers < num_marker_rand) {
        LOGGER.e(0, "can't read " + std::to_string(num_marker_rand) + " SNPs from autosomes for tuning.");
    }
    std::default_random_engine generator;
    uint32_t random_seed;
    if (options_d["seed"] == 0) {
        random_seed = pheno->getSeed();
    } else {
        random_seed = options_d["seed"];
        LOGGER << "Seed used: " << random_seed << std::endl;
    }
    generator.seed(random_seed);
    std::uniform_int_distribution<uint32_t> distribution(0, total_markers_index.size() - 1);
    std::vector<uint32_t> seq_marker_index(num_marker_rand);

    for (int i = 0; i < num_marker_rand; i++) {
        seq_marker_index[i] = distribution(generator);
    }
    std::sort(seq_marker_index.begin(), seq_marker_index.end());
    auto last = std::unique(seq_marker_index.begin(), seq_marker_index.end());
    seq_marker_index.erase(last, seq_marker_index.end());

    num_marker_rand = seq_marker_index.size();
    std::vector<uint32_t> marker_index(num_marker_rand);
    std::transform(seq_marker_index.begin(), seq_marker_index.end(), marker_index.begin(), [&total_markers_index](size_t pos) { return total_markers_index[pos]; });

    int nMarker = 100;

    // get previous threshold
    double preAF = geno->getMAF();
    double preInfo = geno->getFilterInfo();
    double preMiss = geno->getFilterMiss();
    if (options.find("c-inf-no-filter") != options.end()) {
        if (preAF < 0.01) {
            geno->setMAF(0.01);
        }
        if (preInfo < 0.3 && hasInfo) {
            geno->setFilterInfo(0.3);
        }
        if (preMiss < 0.9) {
            geno->setFilterMiss(0.9);
        }
    }

    v_chisq.resize(num_marker_rand);
    grammarGammaEstimates.resize(num_marker_rand);
    bValids.resize(num_marker_rand);
    num_grammar_markers = 0;

    LOGGER << "  reading genotypes..." << std::endl;
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> callBacks;
    callBacks.emplace_back(std::bind(&FastFAM::grammar_func, this, std::placeholders::_1, std::placeholders::_2));
    geno->loopDouble(marker_index, nMarker, true, true, false, false, callBacks);

    if (num_marker_rand != num_grammar_markers) {
        LOGGER.e(0, "some SNPs cannot be read successfully!");
    }

    // reset back
    geno->setMAF(preAF);
    geno->setFilterInfo(preInfo);
    geno->setFilterMiss(preMiss);

    double grammarGammaSum = 0;
    int n_valid_null = 0;

    std::ofstream o_inf;
    bool out_inf = false;
    if (options.find("c-inf") != options.end()) {
        o_inf.open(options["out"] + ".cinf");
        if (!o_inf.is_open()) {
            LOGGER.e(0, "can't open [" + options["out"] + ".cinf] to write.");
        }
        o_inf << "CHR\tSNP\tPOS\tA1\tA2\tcinf\tchisq" << std::endl;
        out_inf = true;
    }
    for (int i = 0; i < num_marker_rand; i++) {
        if (bValids[i]) {
            grammarGammaSum += grammarGammaEstimates[i];
            n_valid_null++;
            if (out_inf) {
                o_inf << marker->getMarkerStrExtract(marker_index[i]) << "\t" << grammarGammaEstimates[i] << "\t" << v_chisq[i] << std::endl;
            }
            // added by longda.
            if (i >= soft_cap && n_valid_null >= nMarker) {
                LOGGER << "Tuning of Gamma finished at the " << i << "th SNP." << std::endl;
                break;
            }
        }
    }
    if (out_inf) {
        o_inf.close();
    }

    if (n_valid_null < 100) {
        LOGGER.e(0, "not enough valid null SNPs (<100). \nYou may check if too variants are removed by a filter, e.g., MAF.");
    }

    grammarGamma = grammarGammaSum / n_valid_null;
    LOGGER.i(0, "Mean GRAMMAR-Gamma value = " + std::to_string(grammarGamma));
    LOGGER << "Tuning of Gamma finished " << LOGGER.tp("tuning") << " seconds." << std::endl;
    inverseVariancePhenotypeScaled = inverseVariancePhenotype.array() / grammarGamma;
    v_chisq.resize(0);
    grammarGammaEstimates.resize(0);
    bValids.resize(0);

    if (inverseVariancePhenotypeScaled.size() != num_indi) {
        LOGGER.e(0, "inconsistent sample size - there may be some unknown bugs.");
    }
    if (options.find("save_resi") != options.end()) {
        std::ofstream oresi((options["out"] + ".fastGWA.residual").c_str());
        std::ofstream ogam((options["out"] + ".fastGWA.gamma").c_str());
        if ((!ogam) || (!oresi)) {
            LOGGER.e(0, "can't write fastGWA-MLM parameters to the file.");
        }
        ogam << grammarGamma << std::endl;
        ogam.close();

        const int numIndividuals = static_cast<int>(num_indi);
        for (int i = 0; i < numIndividuals; i++) {
            oresi << (pheno->get_id(i, i, "\t")[0]) << "\t" << inverseVariancePhenotypeScaled[i] << "\n";
        }
        oresi.close();
        LOGGER << "Saved GRAMMAR-Gamma residual to [" << options["out"] << ".fastGWA(.residual, .gamma)" << "]." << std::endl;
    }
}

void FastFAM::inverseFAM(SpMat& fam, double varianceGenetic, double varianceResidual) {
    LOGGER.i(0, "\nInverting the variance-covariance matrix by " + options["inv_method"] + " (This may take a long time)...");
    LOGGER.ts("INVERSE_FAM");
    SpMat eye(fam.rows(), fam.cols());
    eye.setIdentity();

    // covariance matrix

    fam *= varianceGenetic;
    fam += eye * varianceResidual;

    // inverse
    if (options["inv_method"] == "ldlt") {
        Eigen::SimplicialLDLT<SpMat> ldlt_solver;
        ldlt_solver.compute(fam);

        if (ldlt_solver.info() != Eigen::Success) {
            LOGGER.e(0, "the sparse GRM is not invertible.");
        }

        inverseVariance = ldlt_solver.solve(eye);
    } else {
        LOGGER.e(0, "unknown matrix inverse method.");
    }

    LOGGER.i(0, "The V matrix inverted in " + std::to_string(LOGGER.tp("INVERSE_FAM")) + " sec.");
}

void FastFAM::calculate_gwa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {

    static double iN = 1.0 / (num_indi - (covarFlag ? covar.cols() : 1.0) - 1.0);
    static double SSy = phenoVec.dot(phenoVec);

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < marker_count; i++) {
        item.valid = false;
        item.extractedMarkerIndex = markerIndex[i];
        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xMat(item.geno.data(), num_indi);
        conditionCovarReg(xMat);

        double inverseEffectInformation = 1.0 / xMat.dot(xMat);
        double genotypeInverseVariancePhenotype = xMat.dot(phenoVec);
        double beta_estimate = inverseEffectInformation * genotypeInverseVariancePhenotype;
        double sse = (SSy - beta_estimate * genotypeInverseVariancePhenotype) * iN;
        double se_estimate = sqrt(sse * inverseEffectInformation);
        double z_statistic = beta_estimate / se_estimate;

        beta[i] = (float)beta_estimate;
        se[i] = (float)se_estimate;
        pval[i] = StatLib::pchisqd1(z_statistic * z_statistic);
    }

    output_res(isValids, markerIndex);
}

void FastFAM::calculate_gwa(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {

    if (bSaveBin) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_gwa_marker(genobuf, markerIndex);
        return;
    }

    static double iN = 1.0 / (num_indi - (covarFlag ? covar.cols() : 1.0) - 1.0);
    static double SSy = phenoVec.dot(phenoVec);

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;
    // Bound the decoded genotype block to roughly 8 MB.
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi * sizeof(double)))));
    Eigen::MatrixXd genotype_matrix(num_indi, std::min(batch_size, marker_count));

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto Xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid = false;
            item.extractedMarkerIndex = markerIndex[i];
            geno->getGenoDouble(genobuf, i, &item);

            af[i] = (float)item.af;
            countMarkers[i] = item.nValidN;
            info[i] = item.info;
            isValids[i] = item.valid;
            if (item.valid) {
                memcpy(Xcur.col(j).data(), item.geno.data(), num_indi * sizeof(double));
            } else {
                Xcur.col(j).setZero();
            }
        }

        if (covarFlag) {
            Eigen::MatrixXd projected = covar * (covariatePseudoInverse * Xcur);
            Xcur -= projected;
        }

        Eigen::VectorXd x2 = Xcur.colwise().squaredNorm();
        Eigen::VectorXd xp = Xcur.transpose() * phenoVec;
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!isValids[i]) {
                continue;
            }
            double inverseEffectInformation = 1.0 / x2[j];
            double beta_estimate = inverseEffectInformation * xp[j];
            double sse = (SSy - beta_estimate * xp[j]) * iN;
            double se_estimate = sqrt(sse * inverseEffectInformation);
            double z_statistic = beta_estimate / se_estimate;

            beta[i] = (float)beta_estimate;
            se[i] = (float)se_estimate;
            pval[i] = StatLib::pchisqd1(z_statistic * z_statistic);
        }
    }

    output_res(isValids, markerIndex);
}

void FastFAM::decodeGenoBlock(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex, int start, int count,
                              Eigen::MatrixXd& genotype_matrix, std::vector<uint8_t>& isValids) {
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < count; j++) {
        int i = start + j;
        item.valid = false;
        item.extractedMarkerIndex = markerIndex[i];
        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (item.valid) {
            memcpy(genotype_matrix.col(j).data(), item.geno.data(), num_indi * sizeof(double));
        } else {
            genotype_matrix.col(j).setZero();
        }
    }
}

void FastFAM::calculate_gwa_2df(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    const char* omp_threads = std::getenv("OMP_NUM_THREADS");
    const bool multi_threaded = omp_threads != nullptr && std::atoi(omp_threads) > 1;
    if (bSaveBin || multi_threaded) {
        // Keep the byte-for-byte save-bin output on the original per-marker
        // path. The model-based 2df path also falls back when several BLAS
        // threads make the small block projections cost more than they save.
        calculate_gwa_2df_marker(genobuf, markerIndex);
        return;
    }

    static double iN = 1.0 / (num_indi - (covarFlag ? covar.cols() : 1.0) - 2.0);
    static double SSy = phenoVec.dot(phenoVec);

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    const int batch_size = std::max(1, std::min(16, (int)(8 * 1024 * 1024 / (num_indi * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi, block_cap);
    static thread_local Eigen::VectorXd g_times_envir;

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto Xcur = genotype_matrix.leftCols(cur_size);

        decodeGenoBlock(genobuf, markerIndex, start, cur_size, genotype_matrix, isValids);

        if (covarFlag) {
            // Project once per block; the small covariatePseudoInverse * genotype_matrix product lets the
            // subtraction accumulate directly into genotype_matrix.
            Eigen::MatrixXd HX = covariatePseudoInverse * Xcur;
            Xcur.noalias() -= covar * HX;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!isValids[i]) {
                continue;
            }

            Eigen::Map<const Eigen::VectorXd> xMat(Xcur.col(j).data(), num_indi);
            double x_x = xMat.dot(xMat);
            double x_p = xMat.dot(phenoVec);

            g_times_envir.resize(num_indi);
            g_times_envir = xMat.cwiseProduct(envir_vec_scaled);
            const double g_mean = g_times_envir.mean();
            g_times_envir.array() -= g_mean;

            double xenvir_x = g_times_envir.dot(xMat);
            double xenvir_xenvir = g_times_envir.dot(g_times_envir);
            double xenvir_p = g_times_envir.dot(phenoVec);

            Eigen::Matrix2d ngtv_2nd_deri;
            ngtv_2nd_deri(0, 0) = x_x;
            ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
            ngtv_2nd_deri(1, 1) = xenvir_xenvir;

            Eigen::Matrix2d ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

            Eigen::Vector2d first_deri;
            first_deri(0) = x_p;
            first_deri(1) = xenvir_p;

            Eigen::Vector2d beta_estimate = ngtv_2nd_deri_inv * first_deri;
            double sse = (SSy - beta_estimate[0] * x_p - beta_estimate[1] * xenvir_p) * iN;

            double se_geno_value = sqrt(sse * ngtv_2nd_deri_inv(0, 0));
            double se_interaction_value = sqrt(sse * ngtv_2nd_deri_inv(1, 1));

            double chisq_statistic = first_deri.dot(ngtv_2nd_deri_inv * first_deri) / sse;
            double chisq_geno = pow(beta_estimate[0] / se_geno_value, 2);
            double chisq_interaction = pow(beta_estimate[1] / se_interaction_value, 2);

            beta_geno[i] = (float)beta_estimate(0);
            se_geno[i] = (float)se_geno_value;
            score_geno[i] = (float)chisq_geno;
            p_geno[i] = chisq_geno > 0 ? StatLib::pchisqd1(chisq_geno) : 1;

            beta_interaction[i] = (float)beta_estimate[1];
            se_interaction[i] = (float)se_interaction_value;
            score_interaction[i] = (float)chisq_interaction;
            p_interaction[i] = chisq_interaction > 0 ? StatLib::pchisqd1(chisq_interaction) : 1;

            cov_geno_interaction[i] = (float)(sse * ngtv_2nd_deri_inv(0, 1));

            score[i] = (float)chisq_statistic;
            pval[i] = chisq_statistic > 0 ? StatLib::pchisqd2(chisq_statistic) : 1;
        }
    }

    output_res_2df(isValids, markerIndex);
}

void FastFAM::calculate_gwa_2df_marker(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    static double iN = 1.0 / (num_indi - (covarFlag ? covar.cols() : 1.0) - 2.0);
    static double SSy = phenoVec.dot(phenoVec);

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;

        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xMat(item.geno.data(), num_indi);

        conditionCovarReg(xMat);
        Eigen::VectorXd g_times_envir(num_indi);
        g_times_envir = xMat.cwiseProduct(envir_vec_scaled);
        // center g_times_envir
        g_times_envir -= Eigen::VectorXd::Ones(g_times_envir.size()) * (g_times_envir.mean());

        double x_x = xMat.dot(xMat);
        double xenvir_x = g_times_envir.dot(xMat);
        double xenvir_xenvir = g_times_envir.dot(g_times_envir);

        double x_p = phenoVec.dot(xMat);
        double xenvir_p = phenoVec.dot(g_times_envir);

        Eigen::VectorXd first_deri(2);
        // here the first_deri is not the first derivative of likelihood function. first_deri times variance of residual will be the first derivative
        first_deri(0) = x_p;
        first_deri(1) = xenvir_p;

        // here the ngtv_2nd_deri is not the negative second derivative of likelihood function. ngtv_2nd_deri times variance of residual will be the negative second derivative
        Eigen::MatrixXd ngtv_2nd_deri(2, 2);
        ngtv_2nd_deri(0, 0) = x_x;
        ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
        ngtv_2nd_deri(1, 1) = xenvir_xenvir;

        Eigen::MatrixXd ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

        Eigen::VectorXd beta_estimate = ngtv_2nd_deri_inv * first_deri;

        double sse = (SSy - beta_estimate[0] * x_p - beta_estimate[1] * xenvir_p) * iN;

        Eigen::VectorXd se_estimate(2);
        se_estimate(0) = sqrt(sse * ngtv_2nd_deri_inv(0, 0));
        se_estimate(1) = sqrt(sse * ngtv_2nd_deri_inv(1, 1));

        double chisq_statistic = first_deri.dot(ngtv_2nd_deri_inv * first_deri) / sse;
        double chisq_geno = pow(beta_estimate[0] / se_estimate[0], 2);
        double chisq_interaction = pow(beta_estimate[1] / se_estimate[1], 2);

        beta_geno[i] = (float)beta_estimate(0);
        se_geno[i] = (float)se_estimate(0);
        score_geno[i] = (float)chisq_geno;

        if (chisq_geno > 0) {
            p_geno[i] = StatLib::pchisqd1(chisq_geno);
        } else {
            p_geno[i] = 1;
        }

        beta_interaction[i] = (float)beta_estimate[1];
        se_interaction[i] = (float)se_estimate[1];
        score_interaction[i] = (float)chisq_interaction;

        if (chisq_interaction > 0) {
            p_interaction[i] = StatLib::pchisqd1(chisq_interaction);
        } else {
            p_interaction[i] = 1;
        }

        cov_geno_interaction[i] = (float)(sse * ngtv_2nd_deri_inv(0, 1));

        score[i] = (float)chisq_statistic;
        if (chisq_statistic > 0) {
            pval[i] = StatLib::pchisqd2(chisq_statistic);
        } else {
            pval[i] = 1;
        }
    }

    output_res_2df(isValids, markerIndex);
}

void FastFAM::calculate_gwa_2df_sandwich(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    if (bSaveBin) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_gwa_2df_sandwich_marker(genobuf, markerIndex);
        return;
    }

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi, block_cap);
    Eigen::MatrixXd projected(num_indi, block_cap);
    const double* envir_ptr = envir_vec_scaled.data();
    const double* y_ptr = phenoVec.data();

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto Xcur = genotype_matrix.leftCols(cur_size);

        decodeGenoBlock(genobuf, markerIndex, start, cur_size, genotype_matrix, isValids);

        if (covarFlag) {
            auto projected_cur = projected.leftCols(cur_size);
            projected_cur.noalias() = covar * (covariatePseudoInverse * Xcur);
            Xcur -= projected_cur;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!isValids[i]) {
                continue;
            }

            const double* x_col = Xcur.col(j).data();
            double x_x = 0, x_p = 0, g_sum = 0;
            for (uint32_t row = 0; row < num_indi; row++) {
                const double x_value = x_col[row];
                x_x += x_value * x_value;
                x_p += x_value * y_ptr[row];
                g_sum += x_value * envir_ptr[row];
            }
            const double g_mean = g_sum / num_indi;

            double xenvir_x = 0, xenvir_xenvir = 0, xenvir_p = 0;
            for (uint32_t row = 0; row < num_indi; row++) {
                const double x_value = x_col[row];
                const double g_value = x_value * envir_ptr[row] - g_mean;
                xenvir_x += g_value * x_value;
                xenvir_xenvir += g_value * g_value;
                xenvir_p += g_value * y_ptr[row];
            }

            Eigen::Matrix2d ngtv_2nd_deri;
            ngtv_2nd_deri(0, 0) = x_x;
            ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
            ngtv_2nd_deri(1, 1) = xenvir_xenvir;

            Eigen::Matrix2d ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

            Eigen::Vector2d first_deri;
            first_deri(0) = x_p;
            first_deri(1) = xenvir_p;

            Eigen::Vector2d beta_estimate = ngtv_2nd_deri_inv * first_deri;

            const double a00 = ngtv_2nd_deri_inv(0, 0);
            const double a01 = ngtv_2nd_deri_inv(0, 1);
            const double a11 = ngtv_2nd_deri_inv(1, 1);

            double B00 = 0, B01 = 0, B11 = 0;
            for (uint32_t row = 0; row < num_indi; row++) {
                const double x_value = x_col[row];
                const double g_value = x_value * envir_ptr[row] - g_mean;
                const double hat = a00 * x_value * x_value + 2.0 * a01 * x_value * g_value + a11 * g_value * g_value;
                const double residual = y_ptr[row] - x_value * beta_estimate[0] - g_value * beta_estimate[1];
                const double corrected = residual * residual / (1.0 - hat);
                B00 += x_value * x_value * corrected;
                B01 += x_value * g_value * corrected;
                B11 += g_value * g_value * corrected;
            }

            // sandwich variance is (-A)^(-1) * B * (-A)^(-1)
            const double s00 = a00 * a00 * B00 + 2.0 * a00 * a01 * B01 + a01 * a01 * B11;
            const double s01 = a00 * a01 * B00 + (a00 * a11 + a01 * a01) * B01 + a01 * a11 * B11;
            const double s11 = a01 * a01 * B00 + 2.0 * a01 * a11 * B01 + a11 * a11 * B11;

            if (!std::isnan(s00 + s01 + s01 + s11)) {
                const double det = s00 * s11 - s01 * s01;
                double chisq_statistic = (beta_estimate[0] * (s11 * beta_estimate[0] - s01 * beta_estimate[1]) + beta_estimate[1] * (s00 * beta_estimate[1] - s01 * beta_estimate[0])) / det;

                double se_geno_value = sqrt(s00);
                double se_interaction_value = sqrt(s11);

                double chisq_geno = pow(beta_estimate[0] / se_geno_value, 2);
                double chisq_interaction = pow(beta_estimate[1] / se_interaction_value, 2);

                beta_geno[i] = (float)beta_estimate(0);
                se_geno[i] = (float)se_geno_value;
                score_geno[i] = (float)chisq_geno;
                p_geno[i] = chisq_geno > 0 ? StatLib::pchisqd1(chisq_geno) : 1;

                beta_interaction[i] = (float)beta_estimate[1];
                se_interaction[i] = (float)se_interaction_value;
                score_interaction[i] = (float)chisq_interaction;
                p_interaction[i] = chisq_interaction > 0 ? StatLib::pchisqd1(chisq_interaction) : 1;

                cov_geno_interaction[i] = (float)s01;

                score[i] = (float)chisq_statistic;
                pval[i] = chisq_statistic > 0 ? StatLib::pchisqd2(chisq_statistic) : 1;
            }
        }
    }

    output_res_2df(isValids, markerIndex);
}

void FastFAM::calculate_gwa_2df_sandwich_marker(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;

        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xMat(item.geno.data(), num_indi);
        conditionCovarReg(xMat);
        Eigen::VectorXd g_times_envir(num_indi);
        g_times_envir = xMat.cwiseProduct(envir_vec_scaled);
        // center g_times_envir
        g_times_envir -= Eigen::VectorXd::Ones(g_times_envir.size()) * (g_times_envir.mean());

        double x_x = xMat.dot(xMat);
        double xenvir_x = g_times_envir.dot(xMat);
        double xenvir_xenvir = g_times_envir.dot(g_times_envir);

        double x_p = phenoVec.dot(xMat);
        double xenvir_p = phenoVec.dot(g_times_envir);

        Eigen::VectorXd first_deri(2);
        // here the first_deri is not the first derivative of likelihood function. first_deri times variance of residual will be the first derivative
        first_deri(0) = x_p;
        first_deri(1) = xenvir_p;

        // here the ngtv_2nd_deri is not the negative second derivative of likelihood function. ngtv_2nd_deri times variance of residual will be the negative second derivative
        // -A matrix is ngtv_2nd_deri
        Eigen::MatrixXd ngtv_2nd_deri(2, 2);
        ngtv_2nd_deri(0, 0) = x_x;
        ngtv_2nd_deri(0, 1) = ngtv_2nd_deri(1, 0) = xenvir_x;
        ngtv_2nd_deri(1, 1) = xenvir_xenvir;

        // (-A)^(-1) is ngtv_2nd_deri_inv
        Eigen::MatrixXd ngtv_2nd_deri_inv = ngtv_2nd_deri.inverse();

        Eigen::MatrixXd z_mat(xMat.size(), 2);
        z_mat.col(0) = xMat;
        z_mat.col(1) = g_times_envir;

        Eigen::MatrixXd z_ngtv_2nd_deri_inv = z_mat * ngtv_2nd_deri_inv;
        Eigen::MatrixXd hatDiagonal = (z_ngtv_2nd_deri_inv.cwiseProduct(z_mat)).rowwise().sum();

        Eigen::VectorXd beta_estimate = ngtv_2nd_deri_inv * first_deri;

        Eigen::VectorXd residual = phenoVec - xMat * beta_estimate[0] - g_times_envir * beta_estimate[1];
        Eigen::VectorXd residualSquare = residual.cwiseProduct(residual);
        Eigen::VectorXd correctedResidualSquare = residualSquare.cwiseProduct((Eigen::VectorXd::Ones(hatDiagonal.size()) * (1.0) - hatDiagonal).cwiseInverse());

        // B matrix is b_mat
        Eigen::MatrixXd b_mat(2, 2);
        Eigen::VectorXd x_corrected_residual_square = xMat.cwiseProduct(correctedResidualSquare);
        Eigen::VectorXd xenvir_corrected_residual_square = g_times_envir.cwiseProduct(correctedResidualSquare);
        b_mat(0, 0) = x_corrected_residual_square.dot(xMat);
        b_mat(0, 1) = b_mat(1, 0) = x_corrected_residual_square.dot(g_times_envir);
        b_mat(1, 1) = xenvir_corrected_residual_square.dot(g_times_envir);

        // sandwich variance estimator is (-A)^(-1) * B * (-A)^(-1)
        Eigen::MatrixXd sandwich_variance = ngtv_2nd_deri_inv * b_mat * ngtv_2nd_deri_inv;

        if (std::isnan(sandwich_variance.sum()) == 0) {
            double chisq_statistic = beta_estimate.dot(sandwich_variance.inverse() * beta_estimate);

            Eigen::VectorXd se_estimate(2);
            se_estimate(0) = sqrt(sandwich_variance(0, 0));
            se_estimate(1) = sqrt(sandwich_variance(1, 1));

            double chisq_geno = pow(beta_estimate[0] / se_estimate[0], 2);
            double chisq_interaction = pow(beta_estimate[1] / se_estimate[1], 2);

            beta_geno[i] = (float)beta_estimate(0);
            se_geno[i] = (float)se_estimate(0);
            score_geno[i] = (float)chisq_geno;

            if (chisq_geno > 0) {
                p_geno[i] = StatLib::pchisqd1(chisq_geno);
            } else {
                p_geno[i] = 1;
            }

            beta_interaction[i] = (float)beta_estimate[1];
            se_interaction[i] = (float)se_estimate[1];
            score_interaction[i] = (float)chisq_interaction;

            if (chisq_interaction > 0) {
                p_interaction[i] = StatLib::pchisqd1(chisq_interaction);
            } else {
                p_interaction[i] = 1;
            }

            cov_geno_interaction[i] = (float)sandwich_variance(0, 1);

            score[i] = (float)chisq_statistic;
            if (chisq_statistic > 0) {
                pval[i] = StatLib::pchisqd2(chisq_statistic);
            } else {
                pval[i] = 1;
            }
        }
    }

    output_res_2df(isValids, markerIndex);
}

template <typename T>
static void append_binary(std::vector<char>& output_buffer, size_t& offset, const T& value) {
    memcpy(output_buffer.data() + offset, &value, sizeof(T));
    offset += sizeof(T);
}

template <typename T>
static void append_float(std::string& text, T value);
template <typename T>
static void append_integer(std::string& text, T value);

void FastFAM::output_res_spa(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex) {
    int numKept = 0;
    int marker_count = markerIndex.size();
    if (bSaveBin) {
        const std::size_t num_write = 1;
        for (int i = 0; i != marker_count; i++) {
            if (isValids[i]) {
                numKept++;
                osOut << marker->getMarkerStrExtract(markerIndex[i]) << "\n";
                if (fwrite(&af[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write allele frequency to [" + sFileName + ".bin].");
                }

                if (fwrite(&beta[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write beta to [" + sFileName + ".bin].");
                }
                if (fwrite(&se[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write se to [" + sFileName + ".bin].");
                }
                if (fwrite(&pval[i], sizeof(double), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write p to [" + sFileName + ".bin].");
                }
                if (fwrite(&padj[i], sizeof(double), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write Padj to [" + sFileName + ".bin].");
                }

                if (fwrite(&countMarkers[i], sizeof(uint32_t), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write N to [" + sFileName + ".bin].");
                }
                if (hasInfo) {
                    if (fwrite(&info[i], sizeof(float), num_write, bOut) != num_write) {
                        LOGGER.e(0, "can't write INFO score to [" + sFileName + ".bin].");
                    }
                }
            }
        }
    } else {
        std::string row;
        row.reserve(256);
        for (int i = 0; i != marker_count; i++) {
            row.clear();
            row.append(marker->getMarkerStrExtract(markerIndex[i]));
            row.push_back('\t');
            append_integer(row, countMarkers[i]);
            row.push_back('\t');
            if (isValids[i]) {
                numKept++;
                append_float(row, af[i]);
                row.push_back('\t');
                append_float(row, testStatistic[i]);
                row.push_back('\t');
                append_float(row, testStandardError[i]);
                row.push_back('\t');
                append_float(row, pval[i]);
                row.push_back('\t');
                append_float(row, beta[i]);
                row.push_back('\t');
                append_float(row, se[i]);
                row.push_back('\t');
                append_float(row, padj[i]);
                row.push_back('\t');
                append_integer(row, (int)rConverge[i]);
            } else {
                if (!bOutResAll) {
                    continue;
                }
                numKept++;
                append_float(row, af[i]);
                row.append("\tNA\tNA\tNA\tNA\tNA\tNA\tNA");
            }
            if (hasInfo) {
                row.push_back('\t');
                append_float(row, info[i]);
            }
            row.push_back('\n');
            osOut << row;
        }
    }

    numMarkerOutput += numKept;
}

template <typename T>
static void append_float(std::string& text, T value) {
    char text_buffer[32];
    auto result = std::to_chars(text_buffer, text_buffer + sizeof(text_buffer), value, std::chars_format::general, 6);
    text.append(text_buffer, result.ptr - text_buffer);
}

template <typename T>
static void append_integer(std::string& text, T value) {
    char text_buffer[32];
    auto result = std::to_chars(text_buffer, text_buffer + sizeof(text_buffer), value);
    text.append(text_buffer, result.ptr - text_buffer);
}

void FastFAM::output_res(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex) {
    int numKept = 0;
    int marker_count = markerIndex.size();
    if (bSaveBin) {
        size_t record_size = 3 * sizeof(float) + sizeof(double) + sizeof(uint32_t);
        if (hasInfo) record_size += sizeof(float);
        std::vector<char> record_buffer(marker_count * record_size);
        size_t offset = 0;
        for (int i = 0; i != marker_count; i++) {
            if (isValids[i]) {
                numKept++;
                osOut << marker->getMarkerStrExtract(markerIndex[i]) << "\n";
                append_binary(record_buffer, offset, af[i]);
                append_binary(record_buffer, offset, beta[i]);
                append_binary(record_buffer, offset, se[i]);
                append_binary(record_buffer, offset, pval[i]);
                append_binary(record_buffer, offset, countMarkers[i]);
                if (hasInfo) append_binary(record_buffer, offset, info[i]);
            }
        }
        if (offset > 0 && fwrite(record_buffer.data(), 1, offset, bOut) != offset) {
            LOGGER.e(0, "can't write binary results to [" + sFileName + ".bin].");
        }
    } else {
        std::string row;
        row.reserve(256);
        for (int i = 0; i != marker_count; i++) {
            if (isValids[i]) {
                numKept++;
                row.clear();
                row += marker->getMarkerStrExtract(markerIndex[i]);
                row += "\t";
                append_integer(row, countMarkers[i]);
                row += "\t";
                append_float(row, af[i]);
                row += "\t";
                append_float(row, beta[i]);
                row += "\t";
                append_float(row, se[i]);
                row += "\t";
                append_float(row, pval[i]);
                if (hasInfo) {
                    row += "\t";
                    append_float(row, info[i]);
                }
                row += "\n";
                osOut.write(row.data(), row.size());
            } else {
                if (bOutResAll) {
                    numKept++;
                    row.clear();
                    row += marker->getMarkerStrExtract(markerIndex[i]);
                    row += "\t";
                    append_integer(row, countMarkers[i]);
                    row += "\t";
                    append_float(row, af[i]);
                    row += "\tNA\tNA\tNA";
                    if (hasInfo) {
                        row += "\t";
                        append_float(row, info[i]);
                    }
                    row += "\n";
                    osOut.write(row.data(), row.size());
                }
            }
        }
    }

    numMarkerOutput += numKept;
}

void FastFAM::output_res_2df(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex) {
    int numKept = 0;
    int marker_count = markerIndex.size();
    if (bSaveBin) {
        const std::size_t num_write = 1;
        for (int i = 0; i != marker_count; i++) {
            if (isValids[i]) {
                numKept++;
                osOut << marker->getMarkerStrExtract(markerIndex[i]) << "\n";
                if (fwrite(&af[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write allele frequency to [" + sFileName + ".bin].");
                }

                if (fwrite(&beta_geno[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write beta_geno to [" + sFileName + ".bin].");
                }
                if (fwrite(&beta_interaction[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write beta_interaction to [" + sFileName + ".bin].");
                }
                if (fwrite(&se_geno[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write se_geno to [" + sFileName + ".bin].");
                }
                if (fwrite(&se_interaction[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write se_interaction to [" + sFileName + ".bin].");
                }
                if (fwrite(&cov_geno_interaction[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write cov_geno_interaction to [" + sFileName + ".bin].");
                }
                if (fwrite(&score_geno[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write score_geno to [" + sFileName + ".bin].");
                }
                if (fwrite(&score_interaction[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write score_interaction to [" + sFileName + ".bin].");
                }
                if (fwrite(&score[i], sizeof(float), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write score to [" + sFileName + ".bin].");
                }
                if (fwrite(&p_geno[i], sizeof(double), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write p_geno to [" + sFileName + ".bin].");
                }
                if (fwrite(&p_interaction[i], sizeof(double), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write p_interaction to [" + sFileName + ".bin].");
                }
                if (fwrite(&pval[i], sizeof(double), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write p to [" + sFileName + ".bin].");
                }

                if (fwrite(&countMarkers[i], sizeof(uint32_t), num_write, bOut) != num_write) {
                    LOGGER.e(0, "can't write N to [" + sFileName + ".bin].");
                }
                if (hasInfo) {
                    if (fwrite(&info[i], sizeof(float), num_write, bOut) != num_write) {
                        LOGGER.e(0, "can't write INFO score to [" + sFileName + ".bin].");
                    }
                }
            }
        }
    } else {
        for (int i = 0; i != marker_count; i++) {
            if (isValids[i]) {
                numKept++;
                osOut << marker->getMarkerStrExtract(markerIndex[i]) << "\t" << countMarkers[i]
                      << "\t" << af[i] << "\t" << beta_geno[i] << "\t" << beta_interaction[i] << "\t" << se_geno[i] << "\t" << se_interaction[i] << "\t" << cov_geno_interaction[i] << "\t" << score_geno[i] << "\t" << score_interaction[i] << "\t" << score[i] << "\t" << p_geno[i] << "\t" << p_interaction[i] << "\t" << pval[i];
                if (hasInfo) {
                    osOut << "\t" << info[i];
                }
                osOut << "\n";
            } else {
                if (bOutResAll) {
                    numKept++;
                    osOut << marker->getMarkerStrExtract(markerIndex[i]) << "\t" << countMarkers[i]
                          << "\t" << af[i] << "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA";
                    if (hasInfo) {
                        osOut << "\t" << info[i];
                    }
                    osOut << "\n";
                }
            }
        }
    }

    numMarkerOutput += numKept;
}

void FastFAM::calculate_fam(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;

    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;

        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xMat(item.geno.data(), num_indi);

        conditionCovarReg(xMat);

        Eigen::VectorXd inverseVarianceGenotype = inverseVariance * xMat;
        double inverseEffectInformation = 1.0 / inverseVarianceGenotype.dot(xMat);
        double genotypeInverseVariancePhenotype = inverseVarianceGenotype.dot(phenoVec);

        double beta_estimate = inverseEffectInformation * genotypeInverseVariancePhenotype;
        double se_estimate = sqrt(inverseEffectInformation);
        double z_statistic = beta_estimate / se_estimate;

        beta[i] = (float)beta_estimate; //* geno->RDev[cur_raw_marker];
        se[i] = (float)se_estimate;
        pval[i] = StatLib::pchisqd1(z_statistic * z_statistic);
    }
    output_res(isValids, markerIndex);
}

void FastFAM::calculate_grammar(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;
        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xvec(item.geno.data(), num_indi);

        conditionCovarReg(xvec);

        double gtg = xvec.dot(xvec);
        double gt_vi_y = xvec.dot(inverseVariancePhenotypeScaled);

        double beta_estimate = gt_vi_y / gtg;
        double chisq_statistic = beta_estimate * gt_vi_y * grammarGamma;
        double se_estimate = sqrt(beta_estimate * beta_estimate / chisq_statistic);

        beta[i] = (float)beta_estimate; //* geno->RDev[cur_raw_marker];
        se[i] = (float)se_estimate;
        pval[i] = StatLib::pchisqd1(chisq_statistic);
    }

    output_res(isValids, markerIndex);
}

void FastFAM::calculate_mixed_2df(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    // calculate residualized phenotype
    phenoVec = varianceResidualSaved * inverseVariancePhenotype;
    // center residualized phenotype
    phenoVec -= Eigen::VectorXd::Ones(phenoVec.size()) * (phenoVec.mean());

    calculate_gwa_2df(genobuf, markerIndex);
}

void FastFAM::calculate_mixed_2df_sandwich(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    // calculate residualized phenotype
    phenoVec = varianceResidualSaved * inverseVariancePhenotype;
    // center residualized phenotype
    phenoVec -= Eigen::VectorXd::Ones(phenoVec.size()) * (phenoVec.mean());

    calculate_gwa_2df_sandwich(genobuf, markerIndex);
}

void FastFAM::processFAM(std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> callBacks) {
    sFileName = options["out"];
    int buf_size = 23068672;
    osBuf.resize(buf_size);
    osOut.rdbuf()->pubsetbuf(&osBuf[0], buf_size);
    if (options.find("save_bin") == options.end()) {
        bSaveBin = false;
        LOGGER << "fastGWA results will be saved in text format to [" << sFileName << "]." << std::endl;
        osOut.open(sFileName.c_str());
        std::vector<std::string> header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA", "SE", "P"};
        if (hasInfo) header.emplace_back("INFO");
        if (bBinary) {
            header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "T", "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE"};
            if (hasInfo) header.emplace_back("INFO");
        }
        if (has_envir) {
            header = {"CHR", "SNP", "POS", "A1", "A2", "N", "AF1", "BETA_G", "BETA_G_by_E", "SE_G", "SE_G_by_E", "Cov_BETA_G_and_G_by_E", "chisq_G", "chisq_G_by_E", "chisq_2df", "P_G", "P_G_by_E", "P_2df"};
            if (hasInfo) header.emplace_back("INFO");
        }
        std::string header_string = boost::algorithm::join(header, "\t");
        if (!osOut.is_open()) {
            LOGGER.e(0, "can't open [" + sFileName + "] to write.");
        }
        osOut << header_string << std::endl;
    } else {
        bSaveBin = true;
        LOGGER << "fastGWA results will be saved in binary format to [" << sFileName << "(.snpinfo, .bin)]" << std::endl;
        osOut.open((sFileName + ".snpinfo").c_str());
        if (!osOut.is_open()) {
            LOGGER.e(0, "can't open [" + sFileName + ".snpinfo] to write.");
        }
        osOut << "CHR\tSNP\tPOS\tA1\tA2" << std::endl;
        bOut = fopen((sFileName + ".bin").c_str(), "wb");
        if (bOut == nullptr) {
            LOGGER.e(0, "can't open [" + sFileName + ".bin] to write.");
        }
    }

    if (options.find("no_filter") == options.end()) {
        bOutResAll = false;
        double preAF = geno->getMAF();
        double preInfo = geno->getFilterInfo();
        double preMiss = geno->getFilterMiss();
        if (preAF < 1e-10) {
            geno->setMAF(0.0001);
            LOGGER << "  Filtering out variants with MAF < 0.0001, or customise it with --maf flag." << std::endl;
        }
        if (preMiss < 1e-10) {
            geno->setFilterMiss(0.9);
            LOGGER << "  Filtering out variants with missingness rate > 0.10, or customise it with --geno flag." << std::endl;
        }
    } else {
        bOutResAll = true;
    }

    std::vector<uint32_t> extractIndex(marker->count_extract());
    std::iota(extractIndex.begin(), extractIndex.end(), 0);

    int nMarker = 1024;

    beta = new float[nMarker];
    se = new float[nMarker];
    pval = new double[nMarker];

    countMarkers = new uint32_t[nMarker];
    af = new float[nMarker];
    info = new float[nMarker];

    numMarkerOutput = 0;

    bool bCenter = true;
    if (bBinary) {
        testStatistic = new float[nMarker];
        testStandardError = new float[nMarker];
        padj = new double[nMarker];
        rConverge = new uint8_t[nMarker];
    }
    if (has_envir) {
        beta_geno = new float[nMarker];
        beta_interaction = new float[nMarker];
        se_geno = new float[nMarker];
        se_interaction = new float[nMarker];
        cov_geno_interaction = new float[nMarker];
        score_geno = new float[nMarker];
        score_interaction = new float[nMarker];
        score = new float[nMarker];
        p_geno = new double[nMarker];
        p_interaction = new double[nMarker];
    }
    geno->loopDouble(extractIndex, nMarker, true, bCenter, false, false, callBacks);

    osOut.flush();
    osOut.close();
    if (bOut) {
        fflush(bOut);
        fclose(bOut);
    }
    LOGGER << "Saved " << numMarkerOutput << " SNPs." << std::endl;

    delete[] beta;
    delete[] se;
    delete[] pval;
    delete[] countMarkers;
    delete[] af;
    delete[] info;
    if (bBinary) {
        delete[] padj;
        delete[] rConverge;
        delete[] testStatistic;
        delete[] testStandardError;
    }
    if (has_envir) {
        delete[] beta_geno;
        delete[] beta_interaction;
        delete[] se_geno;
        delete[] se_interaction;
        delete[] cov_geno_interaction;
        delete[] score_geno;
        delete[] score_interaction;
        delete[] score;
        delete[] p_geno;
        delete[] p_interaction;
    }
}

int FastFAM::registerOption(std::map<std::string, std::vector<std::string>>& options_in) {
    int returnValue = 0;
    // DEBUG: change to .fastFAM
    options["out"] = options_in["out"][0] + ".fastGWA";

    // Check for genetic data dependency for all fastGWA options
    std::vector<std::string> fast_gwa_options = {"--fastGWA", "--fastGWA-mlm", "--fastGWA-mlm-binary",
                                                 "--fastGWA-mlm-exact", "--fastGWA-lr"};
    bool has_fast_gwa_option = false;
    for (const std::string& option : fast_gwa_options) {
        if (options_in.find(option) != options_in.end()) {
            has_fast_gwa_option = true;
            break;
        }
    }

    if (has_fast_gwa_option) {
        // Check if any genetic data file is provided
        std::vector<std::string> genetic_data_options = {"--bfile", "--bgen", "--mbgen", "--pfile", "--bpfile", "--mpfile", "--mbpfile", "--mbfile"};
        bool has_genetic_data = false;
        for (const std::string& option : genetic_data_options) {
            if (options_in.find(option) != options_in.end()) {
                has_genetic_data = true;
                break;
            }
        }
        if (!has_genetic_data) {
            LOGGER.e(0, "fastGWA requires genetic data to be specified (e.g., --bfile, --pfile, --bgen, etc.).");
        }

        // Check if phenotype file is provided (fastGWA almost always needs explicit --pheno)
        if (options_in.find("--pheno") == options_in.end()) {
            LOGGER.e(0, "fastGWA requires a phenotype file to be specified using --pheno.");
        }
    }

    std::string curFlag = "--fastGWA";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        returnValue++;
        options_in.erase(curFlag);
        LOGGER.e(0, "obsoleted flag. Try --fastGWA-mlm or --fastGWA-mlm-exact.");
    }

    curFlag = "--fastGWA-gram";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        options["grammar"] = "true";
        returnValue++;
        options_in.erase(curFlag);
        LOGGER.e(0, "obsoleted flag. Try --fastGWA-mlm or --fastGWA-mlm-exact.");
    }

    curFlag = "--grm-sparse";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() == 1) {
            options["grmsparse_file"] = options_in[curFlag][0];
        } else {
            LOGGER.e(0, curFlag + "can't deal with 0 or > 1 files.");
        }
        options_in.erase(curFlag);
    }

    curFlag = "--fastGWA-mlm";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        options["grammar"] = "true";
        if (options.find("grmsparse_file") == options.end()) {
            LOGGER.e(0, "--fastGWA-mlm only works with --grm-sparse.");
        }
        returnValue++;
        options_in.erase(curFlag);
    }

    curFlag = "--fastGWA-mlm-binary";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        options["binary"] = "true";
        if (options.find("grmsparse_file") == options.end()) {
            LOGGER.e(0, "--fastGWA-mlm-binary only works with --grm-sparse.");
        }
        returnValue++;
        options_in.erase(curFlag);
    }

    curFlag = "--save-fastGWA-mlm-residual";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options.find("grammar") == options.end()) {
            LOGGER.e(0, curFlag + " can only work with --fastGWA-mlm.");
        }
        options["save_resi"] = "true";
        options_in.erase(curFlag);
    }

    curFlag = "--fastGWA-mlm-exact";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        if (options.find("grmsparse_file") == options.end()) {
            LOGGER.e(0, "--fastGWA-mlm-exact only works with --grm-sparse.");
        }
        returnValue++;
        options_in.erase(curFlag);
    }

    curFlag = "--fastGWA-lr";
    if (options_in.find(curFlag) != options_in.end()) {
        processFunctions.emplace_back("fast_fam");
        if (options.find("grmsparse_file") != options.end()) {
            LOGGER.e(0, "--fastGWA-lr is incompatible with --grm-sparse.");
        }
        returnValue++;
        options_in.erase(curFlag);
    }

    curFlag = "--ge";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() == 2) {
            options["G"] = options_in[curFlag][0];
            options["E"] = options_in[curFlag][1];
        } else {
            LOGGER.e(0, curFlag + " can't handle more than 2 values.");
        }
        options_in.erase(curFlag);
    }

    options["inv_method"] = "ldlt";
    std::vector<std::string> flags = {"--cg", "--ldlt", "--llt", "--pardiso", "--tcg", "--lscg", "--inv-t1"};
    for (auto inv_method_flag : flags) {
        if (options_in.find(inv_method_flag) != options_in.end()) {
            boost::erase_all(inv_method_flag, "--");
            options["inv_method"] = inv_method_flag;
            options_in.erase(inv_method_flag);
        }
    }

    options["VgEstMethod"] = "REML";
    curFlag = "--est-vg";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options["VgEstMethod"] = cur_option[0];
        }
    }

    curFlag = "--save-inv";
    if (options_in.find(curFlag) != options_in.end()) {
        options["save_inv"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--save-bin";
    if (options_in.find(curFlag) != options_in.end()) {
        options["save_bin"] = "yes";
    }

    curFlag = "--no-marker";
    if (options_in.find(curFlag) != options_in.end()) {
        options["no_marker"] = "yes";
    }

    curFlag = "--nofilter";
    if (options_in.find(curFlag) != options_in.end()) {
        options["no_filter"] = "yes";
    }

    curFlag = "--c-inf";
    if (options_in.find(curFlag) != options_in.end()) {
        options["c-inf"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--c-inf-no-filter";
    if (options_in.find(curFlag) != options_in.end()) {
        options["c-inf-no-filter"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--load-inv";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() == 1) {
            options["inv_file"] = options_in[curFlag][0];
        } else {
            LOGGER.e(0, "--load-inv can't load multiple files.");
        }
        options_in.erase(curFlag);
    }

    curFlag = "--model-only";
    bool model_only = false;
    if (options_in.find(curFlag) != options_in.end()) {
        options["model_only"] = "yes";
        model_only = true;
        options_in.erase(curFlag);
    }

    curFlag = "--load-model";
    options["model_file"] = "";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() == 1) {
            options["model_file"] = options_in[curFlag][0];
            if (!checkFileReadable(options["model_file"] + ".mdl.id")) {
                LOGGER.e(0, "can't read " + options["model_file"] + ".mdl.id.");
            }
            if (checkFileReadable(options["model_file"] + ".mdl.bin")) {
                processFunctions.emplace_back("fast_fam");
            } else if (checkFileReadable(options["model_file"] + ".mdl.bin2")) {
                processFunctions.emplace_back("fast_fam");
                options["binary"] = "yes";
            } else {
                LOGGER.e(0, "can't read the model binary file.");
            }
            returnValue++;
        } else {
            LOGGER.e(0, "--load-model can't load multiple files.");
        }
        options_in.erase(curFlag);
    }

    if (model_only && options["model_file"] != "") {
        LOGGER.e(0, "can't generate and load model at the same time.");
    }

    curFlag = "--burden";
    if (options_in.find(curFlag) != options_in.end()) {
        options["regiontest"] = "burden";
    }

    curFlag = "--set-list";
    if (options_in.find(curFlag) != options_in.end()) {
        if (options_in[curFlag].size() >= 1) {
            options["geneset"] = options_in[curFlag][0];
            if (!checkFileReadable(options["geneset"])) {
                LOGGER.e(0, "can't read " + options["geneset"]);
            }
        }
    }

    if (options.find("regiontest") != options.end()) {
        if (options.find("model_file") == options.end()) {
            LOGGER.e(0, "set based test can only be applied to the 2nd step with the --load-model flag.");
        }
        if (options.find("geneset") == options.end()) {
            LOGGER.e(0, "set based test requires to load the set list by the --set-list flag.");
        }
    }

    curFlag = "--save-pheno";
    if (options_in.find(curFlag) != options_in.end()) {
        options["save_pheno"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--joint-covar";
    if (options_in.find(curFlag) != options_in.end()) {
        options["adj_covar"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--force-gwa";
    if (options_in.find(curFlag) != options_in.end()) {
        options["force_gwa"] = "yes";
        options_in.erase(curFlag);
    }

    // no contrain by default
    options["no_constrain"] = "yes";
    curFlag = "--gwa-no-constrain";
    if (options_in.find(curFlag) != options_in.end()) {
        options["no_constrain"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--reml-detail";
    if (options_in.find(curFlag) != options_in.end()) {
        options["reml_detail"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--h2-limit";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options_d["h2_limit"] = stod(cur_option[0]);
        }
    } else {
        // default value 1.6
        options_d["h2_limit"] = 1.6;
    }

    // random seed
    curFlag = "--seed";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options_d["seed"] = stod(cur_option[0]);
        }
    } else {
        options_d["seed"] = 0;
    }

    curFlag = "--rel-only";
    if (options_in.find(curFlag) != options_in.end()) {
        options["rel_only"] = "yes";
        options_in.erase(curFlag);
    } else {
        options["rel_only"] = "no";
    }

    curFlag = "--cv-threshold";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options_d["cv_threshold"] = stod(cur_option[0]);
        }
    } else {
        options_d["cv_threshold"] = 0.1;
    }

    curFlag = "--tao-start";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options_d["tao_start"] = stod(cur_option[0]);
        }
    } else {
        options_d["tao_start"] = 0.0;
    }

    curFlag = "--optimal-rho";
    if (options_in.find(curFlag) != options_in.end()) {
        options["optimal-rho"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--envir";
    if (options_in.find(curFlag) != options_in.end()) {
        options["envir"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--noSandwich";
    if (options_in.find(curFlag) != options_in.end()) {
        options["noSandwich"] = "yes";
        options_in.erase(curFlag);
    }

    curFlag = "--grid-size";
    if (options_in.find(curFlag) != options_in.end()) {
        auto cur_option = options_in[curFlag];
        if (cur_option.size() >= 1) {
            options_d["grid_size"] = stod(cur_option[0]);
        }
    } else {
        // default value 11
        options_d["grid_size"] = 11;
    }

    return returnValue;
}

void FastFAM::processMain() {
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> callBacks;
    for (auto& process_function : processFunctions) {
        if (process_function == "fast_fam") {
            FastFAM ffam;
            if (options.find("save_inv") != options.end()) {
                LOGGER.i(0, "Use --load-inv to load the V inverse file for fastGWA");
                return;
            }
            if (options.find("model_only") != options.end()) {
                LOGGER.i(0, "Use \"--load-model " + options["out"] + "\" to load the model file for further analysis.");
                LOGGER << "Note: the sample IDs (FID IID) in the model file must also present in the genotype file for further association step." << std::endl;
                return;
            }
            bool bBinary = false;
            if (options.find("binary") != options.end()) {
                bBinary = true;
            }
            if (options.find("grmsparse_file") != options.end() && ffam.fam_flag) {
                if (options.find("envir") != options.end()) {
                    if (options.find("noSandwich") != options.end()) {
                        LOGGER.i(0, "\nPerforming fastGWA-GE mixed model association analysis using model-based variance estimator...");
                        callBacks.emplace_back(std::bind(&FastFAM::calculate_mixed_2df, &ffam, std::placeholders::_1, std::placeholders::_2));
                    } else {
                        LOGGER.i(0, "\nPerforming fastGWA-GE mixed model association analysis using model-robust (sandwich) variance estimator...");
                        callBacks.emplace_back(std::bind(&FastFAM::calculate_mixed_2df_sandwich, &ffam, std::placeholders::_1, std::placeholders::_2));
                    }
                } else {
                    if (bBinary) {
                        LOGGER.i(0, "\nPerforming fastGWA generalized linear mixed model association analysis...");
                        callBacks.emplace_back(std::bind(&FastFAM::calculate_spa, &ffam, std::placeholders::_1, std::placeholders::_2));
                    } else {
                        if (options.find("grammar") == options.end()) {
                            LOGGER.i(0, "\nPerforming fastGWA mixed model association analysis (exact test)...");
                            callBacks.emplace_back(std::bind(&FastFAM::calculate_fam, &ffam, std::placeholders::_1, std::placeholders::_2));
                        } else {
                            LOGGER.i(0, "\nPerforming fastGWA mixed model association analysis...");
                            callBacks.emplace_back(std::bind(&FastFAM::calculate_grammar, &ffam, std::placeholders::_1, std::placeholders::_2));
                        }
                    }
                }
            } else {
                if (options.find("envir") != options.end()) {
                    if (options.find("noSandwich") != options.end()) {
                        LOGGER.i(0, "\nPerforming fastGWA-GE linear regression analysis using model-based variance estimator...");
                        callBacks.emplace_back(std::bind(&FastFAM::calculate_gwa_2df, &ffam, std::placeholders::_1, std::placeholders::_2));
                    } else {
                        LOGGER.i(0, "\nPerforming fastGWA-GE linear regression analysis using model-robust (sandwich) variance estimator...");
                        callBacks.emplace_back(std::bind(&FastFAM::calculate_gwa_2df_sandwich, &ffam, std::placeholders::_1, std::placeholders::_2));
                    }
                } else {
                    LOGGER.i(0, "\nPerforming fastGWA linear regression analysis...");
                    callBacks.emplace_back(std::bind(&FastFAM::calculate_gwa, &ffam, std::placeholders::_1, std::placeholders::_2));
                }
            }
            if (options.find("regiontest") != options.end()) {
                ffam.processFAMreg();
            } else {
                ffam.processFAM(callBacks);
            }
            callBacks.clear();
        }
    }
}

void FastFAM::processFAMreg() {
    if (options.find("geneset") == options.end()) {
        LOGGER.e(0, "can't find the region set. Plese specify it by the --set-list flag.");
    }
    sFileName = options["out"];

    LOGGER << "fastGWA-BB results will be saved in text format to [" << sFileName << "]." << std::endl;
    osOut.open(sFileName.c_str());
    std::vector<std::string> header = {"GENE", "START", "END", "VAR_N", "MAF_MEAN", "BETA", "SE", "P"};
    if (bBinary) {
        header = {"GENE", "START", "END", "VAR_N", "MAF_MEAN", "T", "SE_T", "P_noSPA", "BETA", "SE", "P", "CONVERGE"};
    }
    std::string header_string = boost::algorithm::join(header, "\t");
    if (!osOut.is_open()) {
        LOGGER.e(0, "can't open [" + sFileName + "] to write.");
    }
    osOut << header_string << std::endl;

    std::string gfile = options["geneset"];
    LOGGER.i(0, "Reading gene list file from [" + gfile + "]...");
    std::vector<std::pair<std::string, std::vector<uint32_t>>> genelist = marker->read_gene(gfile);
    int numGeneBlock = genelist.size();
    if (numGeneBlock == 0) {
        LOGGER.e(0, "can't find a valid gene in the genotype file.");
    } else {
        LOGGER << "Processing " << numGeneBlock << " genes by " << options["regiontest"] << " test..." << std::endl;
    }

    double preMiss = geno->getFilterMiss();
    if (preMiss < 1e-10) {
        geno->setFilterMiss(0.9);
        LOGGER << "  Filtering out variants with missingness rate > 0.10, or customise it with --geno flag." << std::endl;
    }

    //
    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> calls;
    calls.emplace_back(std::bind(&FastFAM::getX, this, std::placeholders::_1, std::placeholders::_2));
    int nMarker = 100;

    LOGGER.ts("LOOP_SET_TOT");

    for (int i = 0; i < numGeneBlock; i++) {
        std::string genename = genelist[i].first;
        std::vector<uint32_t>& glist = genelist[i].second;
        int curNumMarker = glist.size();
        gAF.resize(curNumMarker);
        gX.resize(num_indi, curNumMarker);
        bValids.resize(curNumMarker);
        gN.resize(curNumMarker);
        num_gene_index = 0;
        geno->loopDouble(glist, nMarker, true, false, false, false, calls, false);

        int move_seg = 0;
        std::vector<uint32_t> keptIndex;
        for (int j = 0; j < curNumMarker; j++) {
            if (!bValids[j]) {
                move_seg++;
            } else {
                if (move_seg != 0) {
                    gX.col(j - move_seg) = gX.col(j);
                    gAF[j - move_seg] = gAF(j);
                    gN[j - move_seg] = gN(j);
                }
                keptIndex.push_back(glist[j]);
            }
        }
        int nValidMarker = curNumMarker - move_seg;
        if (nValidMarker == 0) {
            continue;
        }
        gAF.conservativeResize(nValidMarker);
        gX.conservativeResize(num_indi, nValidMarker);
        gN.conservativeResize(nValidMarker);

        std::vector<bool> bFlip(nValidMarker, false);
        for (int j = 0; j < nValidMarker; j++) {
            if (gAF(j) > 0.5) {
                double flipped_frequency = 1.0 - gAF(j);
                gAF(j) = flipped_frequency;
                gX.col(j) = -gX.col(j).array() + 2.0;
                bFlip[j] = true;
            }
        }

        Eigen::VectorXd weight = StatLib::weightBetaMAF(gAF, 1, 25);
        SpMat weights(nValidMarker, nValidMarker);
        weights.setIdentity();
        weights.diagonal() = weight;

        Eigen::MatrixXd GW = gX * weights;

        Eigen::VectorXd GW1 = GW * Eigen::MatrixXd::Ones(nValidMarker, 1);
        Eigen::VectorXd GW2 = GW1;
        if (bPreciseCovar) {
            conditionCovarBinReg(GW1);
        } else {
            GW1 = GW1.array() - GW1.mean();
        }
        double varSNP = std::sqrt(GW1.dot(dWp.cwiseProduct(GW1)) * grammarGamma);
        SPARes res;
        res.score = GW1.dot(phenoVecMu);
        double chisq = std::abs(res.score) / varSNP;
        res.pval = StatLib::pchisqd1(chisq * chisq);

        res.bConverge = true;
        if (chisq < spaCutOff) {
            res.adjustedPvalue = res.pval;
        } else {
            std::vector<uint32_t> index0;
            index0.reserve(num_indi);
            double thresh = 1e-6;
            for (uint32_t sample_index = 0; sample_index < num_indi; sample_index++) {
                if (GW2[sample_index] > thresh) {
                    index0.push_back(sample_index);
                }
            }

            if (!bPreciseCovar) conditionCovarBinReg(GW1);
            double dot_product = GW1.dot(phenoVec);
            double qinv = dot_product - res.score - res.score;
            SPA spa(mu, dot_product, qinv, GW1, index0);
            spa.saddleProb(&res);
        }

        int convergence_code = (int)res.bConverge;
        double beta_estimate = res.score / (varSNP * varSNP);
        double standard_error = std::abs(beta_estimate) / sqrt(StatLib::qchisqd1(res.adjustedPvalue));

        osOut << genename << "\t" << gAF.size() << "\t" << gAF.mean() << "\t"
              << res.score << "\t" << varSNP << "\t" << res.pval << "\t"
              << beta_estimate << "\t" << standard_error << "\t" << res.adjustedPvalue << "\t" << convergence_code << std::endl;

        int curNGene = i + 1;
        if (curNGene % 2000 == 0) {
            float elapse_time = LOGGER.tp("LOOP_SET_TOT");
            float finished_percent = (float)curNGene / numGeneBlock;
            float remain_time = (1.0 / finished_percent - 1) * elapse_time / 60;

            std::ostringstream ss;
            ss << std::fixed << std::setprecision(1) << "proceeded " << curNGene << " genes. Estimated time remaining " << remain_time << " min";

            LOGGER.i(1, ss.str());
        }
    }
    osOut.close();

    std::ostringstream ss;
    ss << std::fixed << std::setprecision(1) << "All " << numGeneBlock << " genes finished in " << LOGGER.tp("LOOP_SET_TOT") << " sec";
    LOGGER.i(0, ss.str());
}

void FastFAM::getX(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    GenoBufItem item{};
    for (int i = 0; i < marker_count; i++) {
        int index_cur_marker = num_gene_index + i;
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;
        geno->getGenoDouble(genobuf, i, &item);

        bValids[index_cur_marker] = item.valid;
        if (item.valid) {
            Eigen::Map<Eigen::VectorXd> xvec(item.geno.data(), num_indi);
            gX.col(index_cur_marker) = xvec;
            gAF[index_cur_marker] = item.af;
            gN[index_cur_marker] = item.nValidN;
        }
    }
    num_gene_index += marker_count;
}

bool FastFAM::covarGLM(const Eigen::VectorXd& phenoVec, const Eigen::MatrixXd& covar, Eigen::Ref<Eigen::VectorXd> fixedEffects, int maxIter, double thresh) {
    bool bConverge = false;
    int curIter = 0;

    while (curIter < maxIter) {
        Eigen::VectorXd theta = covar * fixedEffects;
        Eigen::VectorXd theta_exp = theta.array().exp();

        Eigen::VectorXd mu = theta_exp.array() / (theta_exp.array() + 1);
        Eigen::VectorXd diags = mu.array() * (-mu.array() + 1);

        // covar.transpose().array().colwise() * diags.array()
        Eigen::MatrixXd XtWX = covar.transpose() * diags.asDiagonal() * covar;
        Eigen::VectorXd comp2 = covar.transpose() * (phenoVec - mu);
        auto xt_wx_solver = XtWX.colPivHouseholderQr();
        if (!xt_wx_solver.isInvertible()) {
            LOGGER.e(0, "XtWX is not invertible.");
        }
        Eigen::VectorXd comp1_2 = xt_wx_solver.solve(comp2);

        Eigen::VectorXd new_beta = fixedEffects + comp1_2;
        Eigen::VectorXd mChange = (fixedEffects - new_beta).array().abs() / (fixedEffects + new_beta).array().abs();
        double cur_thresh = mChange.maxCoeff();
        fixedEffects = new_beta;
        if (cur_thresh < thresh) {
            bConverge = true;
            break;
        }
    }
    return bConverge;
}

double varVector(const Eigen::Ref<Eigen::VectorXd> vec) {
    Eigen::VectorXd vec_mean = vec.array() - vec.mean();
    return (vec_mean.dot(vec_mean) / (vec.size() - 1));
}

double FastFAM::binLogL(double cur_tao, const SpMat& fam, const SpMat& weight_matrix, const Eigen::Ref<Eigen::VectorXd> response, const Eigen::Ref<Eigen::MatrixXd> design_matrix) {
    SpMat covariance_matrix = weight_matrix + cur_tao * fam;
    Eigen::SimplicialLDLT<SpMat> v_ldlt_solver;
    v_ldlt_solver.compute(covariance_matrix);
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the V matrix is not invertible.");
    }

    Eigen::MatrixXd solvedCovariates = v_ldlt_solver.solve(design_matrix); // n*c
    if (v_ldlt_solver.info() != Eigen::Success) {
        LOGGER.e(0, "the ViX matrix is not invertible.");
    }

    Eigen::VectorXd diagonal = v_ldlt_solver.vectorD();
    double logdet_v = diagonal.array().log().sum();

    auto xt_vx_solver = (design_matrix.transpose() * solvedCovariates).colPivHouseholderQr();
    if (!xt_vx_solver.isInvertible()) {
        LOGGER.e(0, "the XtViX matrix is not invertible.");
    }
    double logdet_xt_vx = xt_vx_solver.logAbsDeterminant();

    Eigen::MatrixXd coefficientEstimator = xt_vx_solver.solve(solvedCovariates.transpose()); // c*n
    Eigen::VectorXd PY = v_ldlt_solver.solve(response) - solvedCovariates * (coefficientEstimator * response);

    return (-0.5 * (logdet_v + logdet_xt_vx + response.dot(PY)));
}

bool FastFAM::binGridREML(const SpMat& fam, Eigen::Ref<Eigen::VectorXd> fixedEffects, int maxIter, double threshold) {
    LOGGER << "Performing GLM to get the starting values of beta for the covariates..." << std::endl;
    if (!covarGLM(phenoVec, covar, fixedEffects, maxIter, threshold)) {
        LOGGER.w(0, "GLM didn't converge.");
    }
    LOGGER << "GLM finished, fixed effects: " << fixedEffects.transpose() << std::endl;

    SpMat weight_matrix(num_indi, num_indi);
    weight_matrix.setIdentity();

    // init first run
    Eigen::VectorXd xa_b = covar * fixedEffects;
    Eigen::VectorXd xa_b_exp = xa_b.array().exp();
    mu = xa_b_exp.array() / (xa_b_exp.array() + 1);
    Eigen::VectorXd inverseBinomialVariance = 1.0 / (mu.array() * (-mu.array() + 1));
    // working vector
    Eigen::VectorXd working_response = xa_b.array() + inverseBinomialVariance.array() * (phenoVec - mu).array();
    LOGGER << "Initial Var(Y): " << varVector(working_response) << std::endl;

    double cur_tao = options_d["tao_start"] * varVector(working_response);

    {
        // test the tao val

        weight_matrix.diagonal() = inverseBinomialVariance;
        SpMat covariance_matrix = weight_matrix + cur_tao * fam;
        solverV.compute(covariance_matrix);

        if (solverV.info() != Eigen::Success) {
            LOGGER.e(0, "can't invert the V matrix!");
        }

        inverseVarianceCovariates = solverV.solve(covar); // n*c

        auto xt_vx_solver = (covar.transpose() * inverseVarianceCovariates).colPivHouseholderQr();
        if (!xt_vx_solver.isInvertible()) {
            LOGGER.e(0, "the XtViX matrix is not invertible.");
        }

        fixedEffectEstimator = xt_vx_solver.solve(inverseVarianceCovariates.transpose()); // c*n
        Eigen::VectorXd inverseVarianceWorkingResponse = solverV.solve(working_response);

        fixedEffects = fixedEffectEstimator * working_response;
        xa_b = working_response.array() - inverseBinomialVariance.array() * (inverseVarianceWorkingResponse - inverseVarianceCovariates * fixedEffects).array();
        xa_b_exp = xa_b.array().exp();
        mu = xa_b_exp.array() / (xa_b_exp.array() + 1);
        inverseBinomialVariance = 1.0 / (mu.array() * (-mu.array() + 1));
        working_response = xa_b.array() + inverseBinomialVariance.array() * (phenoVec - mu).array();

        LOGGER << "Initializing with tao: " << cur_tao << ", Var(Y): " << varVector(working_response) << cur_tao << ", fixed effects: " << fixedEffects.transpose() << "." << std::endl;
    }

    bool b_reml = false;
    std::ofstream out;
    if (options.find("reml_detail") != options.end()) {
        b_reml = true;
        out.open(options["out"] + ".reml");
        if (!out) {
            LOGGER.e(0, "failed to open the " + options["out"] + ".reml.");
        }

        out << std::setprecision(std::numeric_limits<double>::digits10);
        out << "index\tlogL\tVg\tVe" << std::endl;
    }

    int curIter = 0;
    bool bConverge = false;
    double tol = 5e-5;
    double abTol = 1e-6;
    int numAbTol = 0;
    std::vector<int> trailsFull = {801, 16, 16, 16, 16, 16, 16};
    std::vector<int> trailsHalf = {201, 16, 16, 16, 16, 16, 16};
    std::vector<int> trailsFine = {51, 16, 16, 16, 16, 16, 16};
    double cutThresh = 0.1;
    int numFullGrid = 3;
    std::vector<double> hisTao(maxIter);
    double startTao, endTao;
    std::vector<int> trails;
    while (curIter < maxIter && (!bConverge) && numAbTol < 5) {
        LOGGER << "------------------------------------" << std::endl;
        double pre_tao = cur_tao;
        Eigen::VectorXd previousFixedEffects = fixedEffects;
        weight_matrix.diagonal() = inverseBinomialVariance;

        double varY = varVector(working_response);
        if (curIter == 0) {
            trails = trailsFull;
            startTao = 0;
            endTao = varY * 1.01;
            LOGGER << "Fine tuning within " << startTao << " ~ " << endTao << " with " << trails[0] << " steps." << std::endl;
        } else if (curIter > 0 & curIter < numFullGrid) {
            trails = trailsHalf;
            startTao = 0;
            endTao = pre_tao * 10;
            if (endTao > varY) {
                endTao = varY * 1.01;
            }
            // make sure don't sacrafice the precision
            int num_steps = (int)((endTao / varY) * trailsFull[0]);
            if (num_steps > trails[0]) {
                trails[0] = num_steps;
            }
            LOGGER << "Fine tuning within " << startTao << " ~ " << endTao << " with " << trails[0] << " steps." << std::endl;
        } else if (curIter == numFullGrid) {
            trails = trailsFine;
            double sum = 0;
            double maxTao = 0, minTao = 10000000;
            for (int i = 0; i < numFullGrid; i++) {
                double curTAO = hisTao[i];
                sum += curTAO;
                if (maxTao < curTAO) maxTao = curTAO;
                if (minTao > curTAO) minTao = curTAO;
            }
            double meanTao = sum / numFullGrid;
            if (meanTao > cutThresh) {
                startTao = 0.8 * minTao;
                endTao = 1.2 * maxTao;
            } else {
                startTao = 0;
                endTao = 1.2 * maxTao;
            }
            LOGGER << "Mean tao in first 3 iterations: " << meanTao << ". Fine tuning within " << startTao << " ~ " << endTao << " ." << std::endl;
        } else if (curIter > 2 * numFullGrid) {
            double sum = 0;
            double maxTao = 0, minTao = 10000000;
            for (int i = curIter - numFullGrid; i < curIter; i++) {
                double curTAO = hisTao[i];
                sum += curTAO;
                if (maxTao < curTAO) maxTao = curTAO;
                if (minTao > curTAO) minTao = curTAO;
            }
            double meanTao = sum / numFullGrid;
            if (meanTao > cutThresh) {
                startTao = 0.8 * minTao;
                endTao = 1.2 * maxTao;
            } else {
                startTao = 0;
                endTao = 1.2 * maxTao;
            }
            LOGGER << "Mean tao in past 3 iterations: " << meanTao << ". Fine tuning within " << startTao << " ~ " << endTao << " .\n"
                   << std::endl;
        }
        double end_log_likelihood = 0;
        std::vector<bool> bEndNAN(trails.size());
        std::vector<double> starts(trails.size());
        std::vector<double> ends(trails.size());
        std::vector<double> steps(trails.size());

        double start = startTao;
        double end = endTao;

        for (std::size_t iter = 0; iter < trails.size(); iter++) {
            int n_trails = trails[iter];
            double step = (end - start) / (n_trails - 1);
            std::vector<double> varcomps(n_trails);
            std::vector<double> logLs(n_trails);

            #pragma omp parallel for
            for (int i = 0; i < n_trails; i++) {
                double tao_value = start + i * step;
                varcomps[i] = tao_value;
                logLs[i] = binLogL(tao_value, fam, weight_matrix, working_response, covar);
            }

            double max_log_likelihood = -1e300;
            double max_varcomp = 0;

            int max_index = 0;
            for (int i = 0; i < n_trails; i++) {
                double logL = logLs[i];
                if (logL > max_log_likelihood) {
                    max_log_likelihood = logL;
                    max_varcomp = varcomps[i];
                    max_index = i;
                }
            }
            if (max_index == 0) {
                start = varcomps[max_index];
                end = varcomps[max_index + 1];
                end_log_likelihood = logLs[max_index + 1];
            } else if (max_index == n_trails - 1) {
                start = varcomps[max_index - 1];
                end = varcomps[max_index];
                end_log_likelihood = logLs[max_index];
            } else {
                start = varcomps[max_index - 1];
                end = varcomps[max_index + 1];
                end_log_likelihood = logLs[max_index + 1];
            }

            if (b_reml) {
                for (std::size_t i = 0; i < logLs.size(); i++) {
                    out << i << "\t" << logLs[i] << "\t" << varcomps[i] << std::endl;
                }
                out << "----------------------------" << std::endl;
            }

            if (!std::isfinite(end_log_likelihood)) {
                bEndNAN[iter] = true;
            } else {
                bEndNAN[iter] = false;
            }
            starts[iter] = start;
            ends[iter] = end;
            steps[iter] = step;

            LOGGER << "Iteration " << iter + 1 << ", step size: " << step << ", logL: " << max_log_likelihood
                   << ". Tao: " << max_varcomp
                   << ", searching range: " << start << " to " << end << std::endl;
            if (b_reml) {
                LOGGER << "\n"
                       << "Upper boundary detail: " << std::endl;
                LOGGER << "  " << "iter\tstep\tstart\tend\tendNAN" << std::endl;
                LOGGER << std::boolalpha;
                for (std::size_t detail_iter = 0; detail_iter < trails.size(); detail_iter++) {
                    LOGGER << "  " << detail_iter << "\t" << steps[detail_iter] << "\t" << starts[detail_iter] << "\t" << ends[detail_iter] << "\t" << bEndNAN[detail_iter] << std::endl;
                }
                LOGGER << std::endl;
            }
        }
        cur_tao = (start + end) / 2.0;
        hisTao[curIter] = cur_tao;
        if (cur_tao < abTol) {
            numAbTol++;
        } else {
            numAbTol = 0;
        }
        SpMat covariance_matrix = weight_matrix + cur_tao * fam;
        solverV.compute(covariance_matrix);

        if (solverV.info() != Eigen::Success) {
            LOGGER.e(0, "can't invert the V matrix.");
        }

        inverseVarianceCovariates = solverV.solve(covar); // n*c

        auto xt_vx_solver = (covar.transpose() * inverseVarianceCovariates).colPivHouseholderQr();
        if (!xt_vx_solver.isInvertible()) {
            LOGGER.e(0, "XtViX is not invertible.");
        }

        fixedEffectEstimator = xt_vx_solver.solve(inverseVarianceCovariates.transpose()); // c*n
        Eigen::VectorXd inverseVarianceWorkingResponse = solverV.solve(working_response);

        fixedEffects = fixedEffectEstimator * working_response;
        xa_b = working_response.array() - inverseBinomialVariance.array() * (inverseVarianceWorkingResponse - inverseVarianceCovariates * fixedEffects).array();
        xa_b_exp = xa_b.array().exp();
        mu = xa_b_exp.array() / (xa_b_exp.array() + 1);
        inverseBinomialVariance = 1.0 / (mu.array() * (-mu.array() + 1));
        working_response = xa_b.array() + inverseBinomialVariance.array() * (phenoVec - mu).array();

        LOGGER << "Iter " << curIter << ", tao: " << cur_tao << ", Var(Y): " << varVector(working_response) << ", fixed effects: " << fixedEffects.transpose() << "." << std::endl;

        double thresh = ((fixedEffects - previousFixedEffects).array().abs() / (fixedEffects.array().abs() + previousFixedEffects.array().abs() + tol)).maxCoeff();
        thresh = std::max(thresh, std::abs((cur_tao - pre_tao) / (cur_tao + pre_tao + tol)));
        if (thresh < tol) {
            bConverge = true;
            break;
        }

        curIter++;
    }

    if (b_reml) {
        out.close();
    }

    if (!bConverge) {
        if (numAbTol >= 5) {
            LOGGER << "fastGWA-BB-REML stopped at a very small tao value." << std::endl;
        } else {
            LOGGER.w(0, "fastGWA-BB-REML did not converge, although the results are reliable in most cases.");
        }
    } else {
        LOGGER << "fastGWA-BB-REML converged." << std::endl;
    }
    // for analysis
    weight_matrix.diagonal() = 1.0 / inverseBinomialVariance.array();
    Eigen::MatrixXd XtW = covar.transpose() * weight_matrix;
    Eigen::MatrixXd XtWX = XtW * covar;
    auto t_solver = XtWX.colPivHouseholderQr();
    if (!t_solver.isInvertible()) {
        LOGGER.e(0, "XtWX is not invertible.");
    }
    covariatePseudoInverse = t_solver.solve(XtW);

    // for
    weight_matrix.diagonal() = inverseBinomialVariance;
    SpMat covariance_matrix = weight_matrix + cur_tao * fam;
    solverV.compute(covariance_matrix);

    taoVal = cur_tao;

    if (solverV.info() != Eigen::Success) {
        LOGGER.e(0, "can't invert the V matrix.");
    }

    inverseVarianceCovariates = solverV.solve(covar); // n*c

    auto xt_vx_solver = (covar.transpose() * inverseVarianceCovariates).colPivHouseholderQr();
    if (!xt_vx_solver.isInvertible()) {
        LOGGER.e(0, "XtViX is not invertible.");
    }

    fixedEffectEstimator = xt_vx_solver.solve(inverseVarianceCovariates.transpose()); // c*n

    return bConverge;
}

void FastFAM::initVar() {
    numi_indi = num_indi;
    phenoVecMu = phenoVec - mu;

    dWp = mu.array() * (-mu.array() + 1);

    if (spaCutOff < 0.1) {
        spaCutOff = 0.1;
    }
}

void FastFAM::initBinary(const SpMat& fam) {

    num_covar = covar.cols();

    Eigen::VectorXd fixedEffects = Eigen::VectorXd::Zero(covar.cols());
    double thresh = 1e-6;
    int maxIter = 200;

    LOGGER.ts("binREML");
    binGridREML(fam, fixedEffects, maxIter, thresh);
    LOGGER << "fastGWA-BB-REML finished in " << LOGGER.tp("binREML") << " seconds." << std::endl;

    initVar();

    if (!bGLMMExact) {
        estBinGamma();
    }

    if (options.find("model_only") != options.end()) {
        LOGGER << "Saving fastGWA-BB model information..." << std::endl;
        std::string id_file = options["out"] + ".mdl.id";
        std::ofstream inv_id(id_file.c_str());
        if (!inv_id) LOGGER.e(0, "failed to write " + options["out"] + ".grm.id");
        std::vector<std::string> ids = pheno->get_id(0, num_indi - 1, "\t");
        for (auto& t_id : ids) {
            inv_id << t_id << "\n";
        }
        inv_id.close();
        LOGGER << "Sample information have been saved to [" << id_file << "]." << std::endl;

        char magic[5];
        magic[0] = 'f';
        magic[1] = 'G';
        magic[2] = 'L';
        magic[3] = 'M';
        magic[4] = '\0';

        std::string bin_file = options["out"] + ".mdl.bin2";
        FILE* pFile = fopen(bin_file.c_str(), "wb");
        // TODO check the output
        fwrite(magic, 5, sizeof(char), pFile);
        fwrite(&num_indi, 1, sizeof(uint32_t), pFile);
        uint32_t col_covar = covar.cols();
        fwrite(&col_covar, 1, sizeof(uint32_t), pFile);
        fwrite(&bPreciseCovar, 1, sizeof(bool), pFile);

        fwrite(&taoVal, 1, sizeof(double), pFile);
        fwrite(&grammarGamma, 1, sizeof(double), pFile);
        fwrite(mu.data(), mu.size(), sizeof(double), pFile);
        fwrite(phenoVec.data(), phenoVec.size(), sizeof(double), pFile);
        fwrite(covar.data(), covar.rows() * covar.cols(), sizeof(double), pFile);
        fwrite(covariatePseudoInverse.data(), covariatePseudoInverse.rows() * covariatePseudoInverse.cols(), sizeof(double), pFile);
        fclose(pFile);
        LOGGER << "Data for model have been saved to [" << bin_file << "]." << std::endl;
    }
    inverseVarianceCovariates.resize(0, 0);
    fixedEffectEstimator.resize(0, 0);
}

void FastFAM::bin_grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    int nMarker = markerIndex.size();
    static thread_local GenoBufItem item;

    if (options.find("save_bin") != options.end()) {
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < nMarker; i++) {
            int index_cur_marker = num_grammar_markers + i;
            item.valid = false;
            item.extractedMarkerIndex = markerIndex[i];
            geno->getGenoDouble(genobuf, i, &item);
            bValids[index_cur_marker] = item.valid;
            if (item.valid) {
                Eigen::Map<Eigen::VectorXd> curGeno(item.geno.data(), num_indi);
                if (bPreciseCovar) conditionCovarBinReg(curGeno);
                Eigen::VectorXd PG = solverV.solve(curGeno) - inverseVarianceCovariates * (fixedEffectEstimator * curGeno);
                Eigen::VectorXd WG = dWp.cwiseProduct(curGeno);
                double gamma_value = curGeno.dot(PG) / curGeno.dot(WG);
                grammarGammaEstimates[index_cur_marker] = gamma_value;
            }
        }
        num_grammar_markers += nMarker;
        return;
    }

    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi * sizeof(double)))));
    Eigen::MatrixXd genotype_matrix(num_indi, std::min(batch_size, nMarker));
    std::vector<uint8_t> isValids(nMarker);

    for (int start = 0; start < nMarker; start += batch_size) {
        int cur_size = std::min(batch_size, nMarker - start);
        auto Xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid = false;
            item.extractedMarkerIndex = markerIndex[i];
            geno->getGenoDouble(genobuf, i, &item);
            isValids[i] = item.valid;
            if (item.valid) {
                memcpy(Xcur.col(j).data(), item.geno.data(), num_indi * sizeof(double));
            } else {
                Xcur.col(j).setZero();
            }
        }

        if (bPreciseCovar) {
            Eigen::MatrixXd projected = covar * (covariatePseudoInverse * Xcur);
            Xcur -= projected;
        }

        Eigen::MatrixXd correction = inverseVarianceCovariates * (fixedEffectEstimator * Xcur);

        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            int index_cur_marker = num_grammar_markers + i;
            bValids[index_cur_marker] = isValids[i];
            if (!isValids[i]) {
                continue;
            }
            Eigen::VectorXd PG = solverV.solve(Xcur.col(j)) - correction.col(j);
            const double* x_col = Xcur.col(j).data();
            double numerator = 0, denominator = 0;
            for (uint32_t row = 0; row < num_indi; row++) {
                const double x_value = x_col[row];
                numerator += x_value * PG[row];
                denominator += x_value * x_value * dWp[row];
            }
            grammarGammaEstimates[index_cur_marker] = numerator / denominator;
        }
    }
    num_grammar_markers += nMarker;
}

void FastFAM::estBinGamma() {
    int num_marker_rand = 2000;
    LOGGER.i(0, "\nTuning parameters using null SNPs...");
    auto total_markers_index = marker->get_extract_index_autosome();
    const int numExtractedMarkers = static_cast<int>(total_markers_index.size());
    if (numExtractedMarkers < num_marker_rand) {
        LOGGER.e(0, "can't read " + std::to_string(num_marker_rand) + " SNPs from the autosomes for tuning.");
    }
    std::random_device rd;
    std::mt19937 gen(seed);
    std::shuffle(total_markers_index.begin(), total_markers_index.end(), gen);

    // get previous threshold
    double preAF = geno->getMAF();
    double preInfo = geno->getFilterInfo();
    double preMiss = geno->getFilterMiss();
    if (options.find("c-inf-no-filter") != options.end()) {
        double mac20 = 10.0 / num_indi;
        if (preAF < mac20) {
            // mac 20
            geno->setMAF(mac20);
        }
        if (preInfo < 0.3 && hasInfo) {
            geno->setFilterInfo(0.3);
        }
        if (preMiss < 0.9) {
            geno->setFilterMiss(0.9);
        }
    }

    num_grammar_markers = 0;

    int nModelSNP = 200;
    int nMarker = 100;
    int curNumModel = 0;

    std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> callBacks;
    callBacks.emplace_back(std::bind(&FastFAM::bin_grammar_func, this, std::placeholders::_1, std::placeholders::_2));
    double cvThreshold = options_d["cv_threshold"];

    LOGGER.ts("tuning");
    while (true) {
        curNumModel += nModelSNP;
        if (curNumModel > num_marker_rand) {
            LOGGER.e(0, "failed to estimate gamma. There are too many signals. You may use --cv-threshold to lower down the threshold.");
        }

        LOGGER << "  reading " << nModelSNP << " SNP..." << std::endl;
        grammarGammaEstimates.resize(curNumModel);
        bValids.resize(curNumModel);

        std::vector<uint32_t> marker_index(total_markers_index.begin() + curNumModel - nModelSNP, total_markers_index.begin() + curNumModel);
        std::sort(marker_index.begin(), marker_index.end());
        geno->loopDouble(marker_index, nMarker, true, true, false, false, callBacks);

        if (curNumModel != num_grammar_markers) {
            LOGGER.e(0, "some SNPs were not read successfully!");
        }

        double grammarGammaSum = 0;
        double grammarGammaSquaredSum = 0;
        int n_valid_null = 0;

        for (int i = 0; i < curNumModel; i++) {
            if (bValids[i]) {
                double curInf = grammarGammaEstimates[i];
                grammarGammaSum += curInf;
                grammarGammaSquaredSum += curInf * curInf;
                n_valid_null++;
            }
        }
        if (n_valid_null < 100) {
            LOGGER << "Not enough null SNPs." << std::endl;
            continue;
        }

        grammarGamma = grammarGammaSum / n_valid_null;

        double sumsq = grammarGammaSquaredSum - grammarGamma * grammarGamma * n_valid_null;
        if (sumsq < 0 && sumsq > -1e-8) {
            sumsq = 0;
        }

        double grammarGammaStandardDeviation = std::sqrt(sumsq / (n_valid_null - 1));
        double coefficientOfVariation = grammarGammaStandardDeviation / grammarGamma;
        if (coefficientOfVariation < cvThreshold) {
            break;
        } else {
            LOGGER << "  GRAMMAR-Gamma value = " << grammarGamma << ", CV = " << coefficientOfVariation << ", rerun " << std::endl;
        }
    }

    // reset back
    geno->setMAF(preAF);
    geno->setFilterInfo(preInfo);
    geno->setFilterMiss(preMiss);

    LOGGER.i(0, "Mean GRAMMAR-Gamma value = " + std::to_string(grammarGamma));
    LOGGER << "Tuning time: " << LOGGER.tp("tuning") << " seconds." << std::endl;
    std::ofstream o_inf;
    bool out_inf = false;
    if (options.find("c-inf") != options.end()) {
        o_inf.open(options["out"] + ".cinf");
        if (!o_inf.is_open()) {
            LOGGER.e(0, "can't open [" + options["out"] + ".cinf] to write.");
        }
        o_inf << "CHR\tSNP\tPOS\tA1\tA2\tcinf" << std::endl;
        out_inf = true;
    }
    if (out_inf) {
        o_inf.close();
    }
    grammarGammaEstimates.resize(0);
    bValids.resize(0);
}

void FastFAM::calculate_spa(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    if (bSaveBin) {
        // Keep the byte-for-byte save-bin output on the original per-marker path.
        calculate_spa_marker(genobuf, markerIndex);
        return;
    }

    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    const int batch_size = std::max(1, std::min(64, (int)(8 * 1024 * 1024 / (num_indi * sizeof(double)))));
    const int block_cap = std::min(batch_size, marker_count);
    Eigen::MatrixXd genotype_matrix(num_indi, block_cap);
    Eigen::MatrixXd x_raw;
    if (bPreciseCovar) {
        x_raw.resize(num_indi, block_cap);
    }
    std::vector<double> means(block_cap);
    static thread_local GenoBufItem item;
    static thread_local Eigen::VectorXd conditioned;
    static thread_local std::vector<uint32_t> index0;

    for (int start = 0; start < marker_count; start += batch_size) {
        int cur_size = std::min(batch_size, marker_count - start);
        auto Xcur = genotype_matrix.leftCols(cur_size);

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            item.valid = false;
            item.extractedMarkerIndex = markerIndex[i];
            geno->getGenoDouble(genobuf, i, &item);

            af[i] = (float)item.af;
            countMarkers[i] = item.nValidN;
            info[i] = item.info;
            isValids[i] = item.valid;
            means[j] = item.mean;
            if (item.valid) {
                memcpy(Xcur.col(j).data(), item.geno.data(), num_indi * sizeof(double));
            } else {
                Xcur.col(j).setZero();
            }
        }

        if (bPreciseCovar) {
            x_raw.leftCols(cur_size) = Xcur;
            Eigen::MatrixXd projected = covar * (covariatePseudoInverse * Xcur);
            Xcur -= projected;
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < cur_size; j++) {
            int i = start + j;
            if (!isValids[i]) {
                continue;
            }

            // One pass over the marker computes the score and the variance
            // denominator used by the null and the saddlepoint paths.
            const double* x_col = Xcur.col(j).data();
            double score_value = 0, weighted = 0;
            for (uint32_t row = 0; row < num_indi; row++) {
                const double x_value = x_col[row];
                score_value += x_value * phenoVecMu[row];
                weighted += x_value * x_value * dWp[row];
            }
            double varSNP = sqrt(weighted * grammarGamma);
            double chisq = std::abs(score_value) / varSNP;
            if (chisq < spaCutOff) {
                double p_value = StatLib::pchisqd1(chisq * chisq);
                testStatistic[i] = (float)score_value;
                testStandardError[i] = (float)varSNP;
                pval[i] = p_value;
                padj[i] = p_value;
                rConverge[i] = 1;
                double beta_estimate = score_value / (varSNP * varSNP);
                beta[i] = (float)beta_estimate;
                // qchisqd1(pchisqd1(chisq^2)) is chisq^2, so the standard
                // error is the same without the inverse-CDF round trip.
                // Keep the original expression at the distribution tails,
                // where the round trip saturates (P = 0 or 1).
                if (p_value > 0 && p_value < 1 && chisq > 0) {
                    se[i] = std::abs(beta_estimate) / chisq;
                } else {
                    se[i] = std::abs(beta_estimate) / sqrt(StatLib::qchisqd1(p_value));
                }
                continue;
            }

            // The score and variance are computed before the extra covariate
            // conditioning that the saddlepoint approximation needs.
            const double* raw_ptr = bPreciseCovar ? x_raw.col(j).data() : x_col;
            Eigen::Map<const Eigen::VectorXd> xvec2(raw_ptr, num_indi);
            Eigen::Map<const Eigen::VectorXd> xscore(x_col, num_indi);
            if (!bPreciseCovar) {
                conditioned.resize(num_indi);
                conditioned = xvec2;
                conditionCovarBinReg(conditioned);
                x_col = conditioned.data();
            }
            Eigen::Map<const Eigen::VectorXd> xvec(x_col, num_indi);

            varSNP = std::sqrt(xscore.dot(dWp.cwiseProduct(xscore)) * grammarGamma);
            SPARes res;
            res.score = xscore.dot(phenoVecMu);
            chisq = std::abs(res.score) / varSNP;
            res.pval = StatLib::pchisqd1(chisq * chisq);
            res.bConverge = true;

            index0.clear();
            double thresh = -means[j] + 1e-6;
            for (uint32_t row = 0; row < num_indi; row++) {
                if (xvec2[row] > thresh) {
                    index0.push_back(row);
                }
            }

            double dot_product = xvec.dot(phenoVec);
            double qinv = dot_product - res.score - res.score;
            SPA spa(mu, dot_product, qinv, xvec, index0);
            spa.saddleProb(&res);

            testStatistic[i] = (float)res.score;
            testStandardError[i] = (float)varSNP;
            pval[i] = res.pval;
            padj[i] = res.adjustedPvalue;
            rConverge[i] = res.bConverge;
            double beta_estimate = res.score / (varSNP * varSNP);
            beta[i] = (float)beta_estimate;
            se[i] = std::abs(beta_estimate) / sqrt(StatLib::qchisqd1(res.adjustedPvalue));
        }
    }

    output_res_spa(isValids, markerIndex);
}

void FastFAM::calculate_spa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex) {
    int marker_count = markerIndex.size();
    std::vector<uint8_t> isValids(marker_count);
    static thread_local GenoBufItem item;
    #pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < marker_count; i++) {
        uint32_t cur_marker = markerIndex[i];
        item.valid = false;
        item.extractedMarkerIndex = cur_marker;
        geno->getGenoDouble(genobuf, i, &item);

        af[i] = (float)item.af;
        countMarkers[i] = item.nValidN;
        info[i] = item.info;
        isValids[i] = item.valid;
        if (!item.valid) {
            continue;
        }

        Eigen::Map<Eigen::VectorXd> xvec(item.geno.data(), num_indi);
        Eigen::VectorXd xvec2 = xvec;

        if (bPreciseCovar) conditionCovarBinReg(xvec);

        double varSNP = std::sqrt(xvec.dot(dWp.cwiseProduct(xvec)) * grammarGamma);

        SPARes res;
        res.score = xvec.dot(phenoVecMu);
        double chisq = std::abs(res.score) / varSNP;

        res.pval = StatLib::pchisqd1(chisq * chisq);

        res.bConverge = true;
        if (chisq < spaCutOff) {
            res.adjustedPvalue = res.pval;
        } else {
            std::vector<uint32_t> index0;
            index0.reserve(num_indi);
            double thresh = -item.mean + 1e-6;
            for (uint32_t sample_index = 0; sample_index < num_indi; sample_index++) {
                if (xvec2[sample_index] > thresh) {
                    index0.push_back(sample_index);
                }
            }

            if (!bPreciseCovar) conditionCovarBinReg(xvec);

            double dot_product = xvec.dot(phenoVec);
            double qinv = dot_product - res.score - res.score;
            SPA spa(mu, dot_product, qinv, xvec, index0);
            spa.saddleProb(&res);
        }

        testStatistic[i] = (float)res.score; //* geno->RDev[cur_raw_marker];
        testStandardError[i] = (float)varSNP;
        pval[i] = res.pval;
        padj[i] = res.adjustedPvalue;
        rConverge[i] = res.bConverge;
        double beta_estimate = res.score / (varSNP * varSNP);
        beta[i] = (float)beta_estimate;
        se[i] = std::abs(beta_estimate) / sqrt(StatLib::qchisqd1(res.adjustedPvalue));
    }

    output_res_spa(isValids, markerIndex);
}
