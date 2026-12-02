#include "analysis/GWASSimulationWorkflow.h"

#include "analysis/GWASSimulation.h"

#include "data/GenotypeData.h"

#include "infra/Logger.h"
#include "infra/RandomNormal.h"
#include "infra/utils.hpp"

#include <Eigen/Dense>

#include <ostream>
#include <string>
#include <utility>
#include <vector>

GWASSimulationWorkflow::GWASSimulationWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void GWASSimulationWorkflow::run() {
    const bool caseControl = _options.caseCount > 0 || _options.controlCount > 0;

    LOGGER << "Simulation parameters:" << std::endl;
    LOGGER << "Number of simulation replicate(s) = " << _options.replicates << " (Default = 1)" << std::endl;
    LOGGER << "Heritability " << (caseControl ? "of liability = " : " = ") << _options.heritability << " (Default = 0.1)" << std::endl;
    if (caseControl) {
        LOGGER << "Disease prevalence = " << _options.prevalence << " (Default = 0.1)" << std::endl;
        LOGGER << "Number of cases = " << _options.caseCount << std::endl;
        LOGGER << "Number of controls = " << _options.controlCount << std::endl;
    }
    LOGGER << std::endl;

    // Read QTL file
    GWASSimulation::QtlFile qtl = GWASSimulation::readQtlFile(_options.qtlFile, _snp_name_map);
    std::vector<std::string> qtl_name = std::move(qtl.names);
    std::vector<int> qtl_pos = std::move(qtl.positions);
    std::vector<int> have_eff = std::move(qtl.haveEffects);
    std::vector<double> qtl_eff = std::move(qtl.effects);
    const int qtl_num = static_cast<int>(qtl_pos.size());
    update_id_map_kp(qtl_name, _snp_name_map, _include);

    // Generate QTL effects
    if (_options.heritability > 0.0) {
        int generated = 0;
        for (int i = 0; i < qtl_num; i++) {
            if (have_eff[i] == 0) {
                qtl_eff[i] = RandomNormal::gasdev(_options.seed);
                generated++;
            }
        }
        if (qtl_num - generated > 0) LOGGER << qtl_num - generated << " user-specified QTL effects." << std::endl;
        if (generated > 0) LOGGER << generated << " unspecified QTL effects are generated from standard normal distribution." << std::endl;

        // _include is sorted by marker position while the QTL rows keep the file
        // order, so both effect vectors are reordered to the marker order.
        std::vector<std::string> vs_buf(qtl_num);
        for (int i = 0; i < qtl_num; i++) vs_buf[i] = _snp_name[_include[i]];
        std::vector<int> indx;
        match_legacy_ids(vs_buf, qtl_name, indx);
        qtl_name = vs_buf;
        std::vector<double> qtl_eff_buf(qtl_eff);
        std::vector<int> qtl_pos_buf(qtl_pos);
        for (int i = 0; i < qtl_num; i++) {
            qtl_eff[i] = qtl_eff_buf[indx[i]];
            qtl_pos[i] = qtl_pos_buf[indx[i]];
        }
    } else {
        qtl_eff.clear();
        qtl_eff.resize(qtl_num, 0.0);
    }

    // Calculate allele frequency
    Eigen::MatrixXf X;
    make_XMat(X);
    eigenVector sd_SNP;
    std_XMat(X, sd_SNP, false, true, _options.effectModel == 0);

    if (_options.emBayesB && !_options.outputCausal) update_id_map_rm(qtl_name, _snp_name_map, _include);
    int seed = _options.seed;
    GWASSimulation::NormalGenerator generator = [&seed] { return RandomNormal::gasdev(seed); };
    GWASSimulation::Input input{
        _options.replicates,
        _options.caseCount,
        _options.controlCount,
        _indi_num,
        _options.heritability,
        _options.prevalence,
        _options.emBayesB,
        qtl_name,
        qtl_pos,
        qtl_eff,
        X,
        _keep,
        _include,
        _ref_A,
        _fid,
        _pid,
        _mu,
        _snp_1,
        _snp_2,
        generator,
        _out,
    };
    GWASSimulation::run(input);
}
