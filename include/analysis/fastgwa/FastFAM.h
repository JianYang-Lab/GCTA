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

#pragma once

#include "analysis/grm/SparseGRM.h"

#include "infra/numeric_backend.h"

#include <Eigen/Dense>
#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>

#include <cstdint>
#include <cstdio>
#include <fstream>
#include <functional>
#include <map>
#include <string>
#include <vector>

class Geno;
class Marker;
class Pheno;

class FastFAM {
  public:
    FastFAM();
    ~FastFAM();

    void calculate_fam(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void calculate_grammar(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa_marker(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa_2df(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa_2df_marker(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa_2df_sandwich(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_gwa_2df_sandwich_marker(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_mixed_2df(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void calculate_mixed_2df_sandwich(uintptr_t* geno, const std::vector<uint32_t>& markerIndex);
    void output_res(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex);
    void output_res_2df(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex);

    void genRandY(uint64_t* genobuf, int marker_count);
    void estBeta(uint64_t* genobuf, int marker_count);

    double MCREML(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig);
    double spREML(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig);
    double sp_reml_2df(const Eigen::Ref<const SpMat> fam, const Eigen::Ref<const Eigen::VectorXd> pheno_values, bool& isSig, const double rho, double& logLikelihood);

    void conditionCovarReg(Eigen::Ref<Eigen::VectorXd> pheno);
    void conditionCovarBinReg(Eigen::Ref<Eigen::VectorXd> adjusted_pheno);

    static int registerOption(std::map<std::string, std::vector<std::string>>& options_in);
    static void processMain();
    void processFAM(std::vector<std::function<void(uintptr_t*, const std::vector<uint32_t>&)>> callBacks);

  private:
    Pheno* pheno;
    Marker* marker;
    Geno* geno;
    uint32_t num_indi;
    int num_covar;
    int numi_indi;
    uint32_t num_marker;
    uint32_t num_finished_marker = 0;
    float* beta = nullptr;
    float* se = nullptr;
    double* pval = nullptr;
    double* padj = nullptr;
    uint8_t* rConverge = nullptr;
    uint32_t* countMarkers = nullptr;
    float* af = nullptr;
    float* info = nullptr;
    bool bOutResAll = false;
    double* p_geno = nullptr;
    double* p_interaction = nullptr;
    float* beta_geno = nullptr;
    float* beta_interaction = nullptr;
    float* se_geno = nullptr;
    float* se_interaction = nullptr;
    float* cov_geno_interaction = nullptr;
    float* score_geno = nullptr;
    float* score_interaction = nullptr;
    float* score = nullptr;

    bool fam_flag;
    Eigen::MatrixXd covariatePseudoInverse, covar;
    bool covarFlag = false;
    bool has_envir = false;
    bool bGrammar = false;
    int num_grammar_markers;
    Eigen::VectorXd inverseVariancePhenotype;
    Eigen::VectorXd inverseVariancePhenotypeScaled;
    double grammarGamma;
    uint64_t finished_rand_marker = 0;
    Eigen::ConjugateGradient<SpMat, Eigen::Lower | Eigen::Upper> solver;
    void grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void decodeGenoBlock(uintptr_t* geno, const std::vector<uint32_t>& markerIndex, int start, int count,
                         Eigen::MatrixXd& genotype_matrix, std::vector<uint8_t>& isValids);
    std::vector<double> v_chisq;
    std::vector<double> grammarGammaEstimates;
    std::vector<uint8_t> bValids;

    // REML
    std::vector<SpMat, Eigen::aligned_allocator<SpMat>> components;
    void logLREML(const Eigen::Ref<const Eigen::VectorXd> pheno_values, const std::vector<double>& varcomp, double& logL, double* Hinv = nullptr);

    void loadModel();

    SpMat inverseVariance;
    std::vector<double> phenos;
    Eigen::VectorXd phenoVec;
    Eigen::VectorXd envirVec;
    Eigen::VectorXd envir_vec_scaled;
    Eigen::VectorXd rawPhenoVec;
    double varianceResidualSaved;

    void inverseFAM(SpMat& fam, double varianceGenetic, double varianceResidual);
    void makeIH(Eigen::MatrixXd& covariate_matrix);
    void grammar(SpMat& fam, double varianceGenetic, double varianceResidual);

    static std::map<std::string, std::string> options;
    static std::map<std::string, double> options_d;
    static std::vector<std::string> processFunctions;
    double fitREML(double logdet, const SpMat& fam, const Eigen::VectorXd& pheno_values);

    // for BOLT reml
    Eigen::MatrixXd rand_y;
    Eigen::MatrixXd rand_beta;
    Eigen::MatrixXd rand_e;

    Eigen::MatrixXd randomInverseVariancePhenotype;
    Eigen::VectorXd remlInverseVariancePhenotype;

    Eigen::MatrixXd randEstBeta;
    Eigen::VectorXd phenoEstBeta;
    uint64_t finished_boltreml_marker = 0;

    int mcTrails;

    bool bSaveBin = false;
    bool bNoSaveMarker = false;
    bool hasInfo = false;
    std::string sFileName;

    std::ofstream osOut;
    FILE* bOut = nullptr;
    std::vector<char> osBuf;
    uint32_t numMarkerOutput = 0;

    uint32_t seed;

    // binary
    bool bBinary = false;
    void loadBinModel();
    Eigen::VectorXd phenoVecMu;

    static bool covarGLM(const Eigen::VectorXd& phenoVec, const Eigen::MatrixXd& covar, Eigen::Ref<Eigen::VectorXd> fixedEffects, int maxIter = 200, double thresh = 1e-6);
    void initBinary(const SpMat& fam);
    Eigen::SimplicialLDLT<SpMat> solverV;
    Eigen::MatrixXd inverseVarianceCovariates;
    Eigen::MatrixXd fixedEffectEstimator;
    Eigen::VectorXd mu;
    Eigen::VectorXd dWp;

    bool bGLMMExact = false;
    double binGamma;
    double taoVal;
    double spaCutOff = 2;
    void estBinGamma();
    void bin_grammar_func(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void calculate_spa(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void calculate_spa_marker(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    void getX(uintptr_t* genobuf, const std::vector<uint32_t>& markerIndex);
    bool binGridREML(const SpMat& fam, Eigen::Ref<Eigen::VectorXd> fixedEffects, int maxIter, double threshold);
    double binLogL(double cur_tao, const SpMat& fam, const SpMat& weight_matrix, const Eigen::Ref<Eigen::VectorXd> response, const Eigen::Ref<Eigen::MatrixXd> design_matrix);

    void output_res_spa(const std::vector<uint8_t>& isValids, const std::vector<uint32_t> markerIndex);
    float* testStatistic = nullptr;
    float* testStandardError = nullptr;

    void initVar();
    bool bPreciseCovar = false;

    // gene
    void processFAMreg();
    Eigen::MatrixXd gX;
    Eigen::VectorXd gAF;
    Eigen::VectorXd gN;
    int num_gene_index;
};
