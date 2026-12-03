#include "analysis/stat/StatLib.h"

#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"
#include "cli/OptionSpec.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <cstddef>
#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyRemlOption(LegacyRemlOptions& options,
                           LegacyGrmOptions& grm,
                           LegacyGeneralOptions& general,
                           const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::HeReg:
        options.heRegFlag = true;
        general.threadFlag = true;
        LOGGER << "--HEreg" << std::endl;
        break;
    case LegacyOptionId::HeRegBivar:
        options.heRegBivarFlag = true;
        general.threadFlag = true;
        if (option.values.size() == 1) {
            LOGGER.e(0,
                     "\n --HEreg-bivar. Please specify two traits for the bivariate HE regression analysis.");
        }
        if (option.values.empty()) {
            options.mphen = 1;
            options.mphen2 = 2;
        } else {
            options.mphen = static_cast<int>(option.integer(0));
            options.mphen2 = static_cast<int>(option.integer(1));
        }
        if (options.mphen < 1 || options.mphen2 < 1 || options.mphen == options.mphen2) {
            LOGGER.e(0, "\n --HEreg-bivar. Invalid input parameters.");
        }
        LOGGER << "--HEreg-bivar " << options.mphen << " " << options.mphen2
               << std::endl;
        break;
    case LegacyOptionId::Reml:
        options.remlFlag = true;
        general.threadFlag = true;
        LOGGER << "--reml" << std::endl;
        if (grm.mGrmFlag) options.noLrt = true;
        break;
    case LegacyOptionId::Prevalence:
        options.prevalenceFlag = true;
        options.prevalence = option.real();
        LOGGER << "--prevalence " << options.prevalence << std::endl;
        if (options.prevalence <= 0 || options.prevalence >= 1) {
            LOGGER.e(0, "\n --prevalence should be between 0 to 1.\n");
        }
        break;
    case LegacyOptionId::RemlPredRand:
        options.predRandEff = true;
        LOGGER << "--reml-pred-rand" << std::endl;
        break;
    case LegacyOptionId::CvBlup:
        options.cvBlup = true;
        LOGGER << "--cvblup" << std::endl;
        break;
    case LegacyOptionId::RemlEstFix:
        options.estFixEff = true;
        LOGGER << "--reml-est-fix" << std::endl;
        break;
    case LegacyOptionId::RemlEstFixVarcov:
        options.estFixEff = true;
        options.estFixEffVar = true;
        LOGGER << "--reml-est-fix-varcov" << std::endl;
        break;
    case LegacyOptionId::RemlAlg:
        options.remlMtd = static_cast<int>(option.integer());
        LOGGER << "--reml-alg " << options.remlMtd << std::endl;
        if (options.remlMtd < 0 || options.remlMtd > 2) {
            LOGGER.e(0, "\n  --reml-alg should be 0, 1 or 2.\n");
        }
        break;
    case LegacyOptionId::RemlNoConstrain:
        options.remlFlag = true;
        options.noConstrain = true;
        LOGGER << "--reml-no-constrain" << std::endl;
        break;
    case LegacyOptionId::RemlPriors:
        for (std::size_t index = 0; index < option.values.size(); index++) {
            options.remlPriors.push_back(option.real(index));
        }
        LOGGER << "--reml-priors ";
        {
            bool errFlag = false;
            for (const double value : options.remlPriors) {
                LOGGER << value << " ";
                if (value > 1.0 || value < -10.0) errFlag = true;
            }
            LOGGER << std::endl;
            if (errFlag || options.remlPriors.empty()) {
                LOGGER.e(0,
                         "\n  --reml-priors. Prior values of variance explained should be between 0 and 1.\n");
            }
        }
        break;
    case LegacyOptionId::RemlPriorsVar:
    case LegacyOptionId::RemlFixedVar:
        if (option.id == static_cast<OptionId>(LegacyOptionId::RemlFixedVar)) {
            options.remlFixedVarFlag = true;
        }
        for (std::size_t index = 0; index < option.values.size(); index++) {
            options.remlPriorsVar.push_back(option.real(index));
        }
        LOGGER << option.flag << " ";
        {
            bool errFlag = false;
            for (const double value : options.remlPriorsVar) {
                LOGGER << value << " ";
                if (value < 0.0) errFlag = true;
            }
            (void)errFlag;
            LOGGER << std::endl;
            if (options.remlPriorsVar.empty()) {
                LOGGER.e(0, "\n  " + option.flag + ". Prior values of variance components are required.\n");
            }
        }
        break;
    case LegacyOptionId::RemlNoLrt:
        options.noLrt = true;
        LOGGER << "--reml-no-lrt" << std::endl;
        break;
    case LegacyOptionId::RemlLrt:
        options.noLrt = false;
        options.remlLrtFlag = true;
        options.remlDrop.clear();
        for (std::size_t index = 0; index < option.values.size(); index++) {
            options.remlDrop.push_back(
                static_cast<int>(option.integer(index)));
        }
        LOGGER << "--reml-lrt ";
        {
            bool errFlag = false;
            for (const int value : options.remlDrop) {
                LOGGER << value << " ";
                if (value < 1) errFlag = true;
            }
            LOGGER << std::endl;
            if (errFlag || options.remlDrop.empty()) {
                LOGGER.e(0,
                         "\n invalid values specified after --reml-lrt.\n");
            }
        }
        break;
    case LegacyOptionId::RemlMaxit:
        options.maxIter = static_cast<int>(option.integer());
        LOGGER << "--reml-maxit " << options.maxIter << std::endl;
        if (options.maxIter < 1 || options.maxIter > 10000) {
            LOGGER.e(0,
                     "\n --reml-maxit should be within the range from 1 to 10000.\n");
        }
        break;
    case LegacyOptionId::RemlBendV:
        LOGGER << "--reml-bendV " << std::endl;
        break;
    case LegacyOptionId::RemlForceConverge:
        options.remlForceConvergeFlag = true;
        LOGGER << "--reml-force-converge " << std::endl;
        break;
    case LegacyOptionId::RemlAllowNoConverge:
        options.remlNoConvergeFlag = true;
        LOGGER << "--reml-allow-no-converge " << std::endl;
        break;
    case LegacyOptionId::RemlBending:
        options.remlBending = true;
        LOGGER << "--reml-bending " << std::endl;
        break;
    case LegacyOptionId::RemlAmzvc:
        options.remlAllowConstrainRun = true;
        LOGGER << "--reml-amzvc" << std::endl;
        break;
    case LegacyOptionId::RemlDiagOne:
        options.remlDiagOne = true;
        LOGGER << "--reml-diag-one " << std::endl;
        break;
    case LegacyOptionId::RemlDiagVAdj:
        options.remlDiagVAdj = static_cast<int>(option.integer());
        LOGGER << "--reml-diagV-adj " << options.remlDiagVAdj << std::endl;
        break;
    case LegacyOptionId::RemlDiagMul:
        options.remlDiagMul = option.real();
        LOGGER << "--reml-diag-mul " << options.remlDiagMul << std::endl;
        break;
    case LegacyOptionId::RemlInvMtd:
        options.remlInvMethod = static_cast<int>(option.integer());
        LOGGER << "--reml-inv-mtd " << options.remlInvMethod << std::endl;
        break;
    case LegacyOptionId::Pheno:
        options.phenFile = option.text();
        LOGGER << "--pheno " << options.phenFile << std::endl;
        CommFunc::FileExist(options.phenFile);
        break;
    case LegacyOptionId::Mpheno:
        options.mphen = static_cast<int>(option.integer());
        LOGGER << "--mpheno " << options.mphen << std::endl;
        if (options.mphen < 1) LOGGER.e(0, "--mpheno should be > 0.");
        break;
    case LegacyOptionId::Qcovar:
        options.qcovarFile = option.text();
        LOGGER << "--qcovar " << options.qcovarFile << std::endl;
        CommFunc::FileExist(options.qcovarFile);
        break;
    case LegacyOptionId::Covar:
        options.covarFile = option.text();
        LOGGER << "--covar " << options.covarFile << std::endl;
        CommFunc::FileExist(options.covarFile);
        break;
    case LegacyOptionId::RemlResDiag:
        options.weightFile = option.text();
        LOGGER << "--reml-res-diag " << options.weightFile << std::endl;
        CommFunc::FileExist(options.weightFile);
        break;
    case LegacyOptionId::Gxqe:
        options.qgxeFile = option.text();
        LOGGER << "--gxqe " << options.qgxeFile << std::endl;
        CommFunc::FileExist(options.qgxeFile);
        break;
    case LegacyOptionId::Gxe:
        options.gxeFile = option.text();
        LOGGER << "--gxe " << options.gxeFile << std::endl;
        CommFunc::FileExist(options.gxeFile);
        break;
    case LegacyOptionId::BlupSnp:
        options.blupSnpFlag = true;
        options.blupIndiFile = option.text();
        LOGGER << "--blup-snp " << options.blupIndiFile << std::endl;
        CommFunc::FileExist(options.blupIndiFile);
        break;
    case LegacyOptionId::RemlWfam:
        options.remlFlag = true;
        options.withinFamily = true;
        LOGGER << "--reml-wfam " << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

void applyLegacyBivarRemlOption(LegacyRemlOptions& options,
                                LegacyGeneralOptions& general,
                                const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::RemlBivar:
        options.bivarRemlFlag = true;
        general.threadFlag = true;
        if (option.values.size() == 1) {
            LOGGER.e(0,
                     "\n --reml-bivar. Please specify two traits for the bivariate REML analysis.");
        }
        if (option.values.empty()) {
            options.mphen = 1;
            options.mphen2 = 2;
        } else {
            options.mphen = static_cast<int>(option.integer(0));
            options.mphen2 = static_cast<int>(option.integer(1));
        }
        if (options.mphen < 1 || options.mphen2 < 1 || options.mphen == options.mphen2) {
            LOGGER.e(0, "\n --reml-bivar. Invalid input parameters.");
        }
        LOGGER << "--reml-bivar " << options.mphen << " " << options.mphen2
               << std::endl;
        break;
    case LegacyOptionId::RemlBivarPrevalence:
        if (option.values.empty() || option.values.size() > 2) {
            LOGGER.e(0,
                     "\n  --reml-bivar-prevalence. Please specify the prevalence of the two diseases.");
        }
        if (option.values.size() == 2) {
            const double first = option.real(0);
            const double second = option.real(1);
            if (first < 0.0 || first > 1.0 || second < 0.0 || second > 1.0) {
                LOGGER.e(0,
                         "\n  --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
            }
            LOGGER << "--reml-bivar-prevalence " << first << " " << second
                   << std::endl;
            options.prevalence = first;
            options.prevalence2 = second;
        } else {
            const double value = option.real(0);
            if (value < 0.0 || value > 1.0) {
                LOGGER.e(0,
                         "\n --reml-bivar-prevalence. Disease prevalence should be between 0 and 1.");
            }
            LOGGER << "--reml-bivar-prevalence " << value << std::endl;
            options.prevalence = options.prevalence2 = value;
        }
        break;
    case LegacyOptionId::RemlBivarNocove:
        options.ignoreCe = true;
        LOGGER << "--reml-bivar-nocove" << std::endl;
        break;
    case LegacyOptionId::RemlBivarLrtRg:
        for (std::size_t index = 0; index < option.values.size(); index++) {
            options.fixedRgVal.push_back(option.real(index));
        }
        LOGGER << "--reml-bivar-lrt-rg ";
        {
            bool errFlag = false;
            for (const double value : options.fixedRgVal) {
                LOGGER << value << " ";
                if (value > 1.0 || value < -1.0) errFlag = true;
            }
            LOGGER << std::endl;
            if (errFlag || options.fixedRgVal.empty()) {
                LOGGER.e(0,
                         "\n --reml-bivar-lrt-rg. Any input parameter should be within the range from -1 to 1.\n");
            }
            bool haveZero = false;
            if (StatLib::nearlyEqual(options.fixedRgVal[0], 0.0)) {
                haveZero = true;
            }
            for (std::size_t index = 1; index < options.fixedRgVal.size();
                 index++) {
                if ((StatLib::nearlyNotEqual(options.fixedRgVal[0], 0.0) && haveZero) || (StatLib::nearlyEqual(options.fixedRgVal[0], 0.0) && !haveZero)) {
                    LOGGER.e(0,
                             "\n --reml-bivar-lrt-rg. Input parameters should be all zero or all non-zero values.\n");
                }
            }
        }
        break;
    case LegacyOptionId::RemlBivarNoConstrain:
        options.bivarNoConstrain = true;
        LOGGER << "--reml-bivar-no-constrain" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
