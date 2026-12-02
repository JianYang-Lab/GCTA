#include "analysis/GRMConstructionWorkflow.h"

#include "analysis/GRMBuilder.h"

#include "data/GenotypeData.h"

#include <string>
#include <utility>

GRMConstructionWorkflow::GRMConstructionWorkflow(GenotypeData&& data, Options options)
    : GenotypeData(std::move(data)), _options(std::move(options)) {
}

void GRMConstructionWorkflow::run() {
    if (!_options.dominance && _options.xchr) check_chrX();
    else check_autosome();

    bool have_mis = false;
    if (_options.dominance) have_mis = make_XMat_d(_geno);
    else have_mis = make_XMat(_geno);

    eigenVector sd_SNP;
    if (_options.method == 0) {
        if (_options.dominance) std_XMat_d(_geno, sd_SNP, false, true);
        else {
            if (_options.subpopulationFile.empty()) std_XMat(_geno, sd_SNP, _options.xchr, false, true);
            else std_XMat_subpopu(_options.subpopulationFile, _geno, sd_SNP, _options.xchr, false, true);
        }
    } else {
        if (_options.dominance) std_XMat_d(_geno, sd_SNP, false, false);
        else std_XMat(_geno, sd_SNP, _options.xchr, false, false);
    }

    std::string out_buf = _out;
    if (!_options.associationOnly && _options.dominance) _out += ".d";
    GRMBuilder::Input input{_geno, _grm, _grm_N, _include, _keep, _mu, sd_SNP,
                            _options.dominance, _options.xchr, _options.inbred, _options.outputBinary, _options.method,
                            _options.associationOnly, _options.diagonalF3, have_mis, _dosage_flag, _fid, _pid, _out};
    GRMBuilder::build(input);
    _out = out_buf;
}
