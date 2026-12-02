#include "cli/LegacyOptionSpec.h"
#include "cli/OptionParser.h"

#include "infra/CommFunc.h"
#include "infra/Logger.h"

#include <ostream>
#include <stdexcept>
#include <string>

namespace cli {

void applyLegacyDataOption(LegacyDataOptions& options,
                           LegacyGeneralOptions& general,
                           const ParsedOption& option) {
    switch (static_cast<LegacyOptionId>(option.id)) {
    case LegacyOptionId::Bfile:
        options.bfileFlag = 1;
        options.bfile = option.text();
        LOGGER << "--bfile " << options.bfile << std::endl;
        break;
    case LegacyOptionId::Mbfile:
        options.bfileFlag = 2;
        options.bfileList = option.text();
        LOGGER << "--mbfile " << options.bfileList << std::endl;
        break;
    case LegacyOptionId::MakeBed:
        options.makeBedFlag = true;
        LOGGER << "--make-bed " << std::endl;
        break;
    case LegacyOptionId::Bfile2:
        options.bfile2Flag = true;
        options.bfile2 = option.text();
        LOGGER << "--bfile2 " << options.bfile2 << std::endl;
        break;
    case LegacyOptionId::DosageMach:
        options.doseMachFlag = true;
        options.doseBeagleFlag = false;
        options.doseFile = option.text(0);
        options.doseInfoFile = option.text(1);
        LOGGER << "--dosage-mach " << options.doseFile << " "
               << options.doseInfoFile << std::endl;
        break;
    case LegacyOptionId::DosageMachGz:
        options.doseMachGzFlag = true;
        options.doseBeagleFlag = false;
        options.doseFile = option.text(0);
        options.doseInfoFile = option.text(1);
        LOGGER << "--dosage-mach-gz " << options.doseFile << " "
               << options.doseInfoFile << std::endl;
        break;
    case LegacyOptionId::DosageBeagle:
        options.doseBeagleFlag = true;
        options.doseMachFlag = false;
        options.doseMachGzFlag = false;
        options.doseFile = option.text(0);
        options.doseInfoFile = option.text(1);
        LOGGER << "--dosage-beagle " << options.doseFile << " "
               << options.doseInfoFile << std::endl;
        break;
    case LegacyOptionId::ImputRsq:
        options.doseRsqCutoff = option.real();
        LOGGER << "--imput-rsq " << options.doseRsqCutoff << std::endl;
        if (options.doseRsqCutoff < 0.0 || options.doseRsqCutoff > 1.0) {
            LOGGER.e(0, "\n  --imput-rsq should be within the range from 0 to 1.\n");
        }
        break;
    case LegacyOptionId::UpdateImputRsq:
        options.updateImpRsqFile = option.text();
        LOGGER << "--update-imput-rsq " << options.updateImpRsqFile << std::endl;
        CommFunc::FileExist(options.updateImpRsqFile);
        break;
    case LegacyOptionId::UpdateFreq:
        options.updateFreqFile = option.text();
        LOGGER << "--update-freq " << options.updateFreqFile << std::endl;
        CommFunc::FileExist(options.updateFreqFile);
        break;
    case LegacyOptionId::UpdateRefAllele:
        options.updateRefAFile = option.text();
        LOGGER << "--update-ref-allele " << options.updateRefAFile << std::endl;
        CommFunc::FileExist(options.updateRefAFile);
        break;
    case LegacyOptionId::Keep:
        options.keepIndiFile = option.text();
        LOGGER << "--keep " << options.keepIndiFile << std::endl;
        CommFunc::FileExist(options.keepIndiFile);
        break;
    case LegacyOptionId::Remove:
        options.removeIndiFile = option.text();
        LOGGER << "--remove " << options.removeIndiFile << std::endl;
        CommFunc::FileExist(options.removeIndiFile);
        break;
    case LegacyOptionId::UpdateSex:
        options.updateSexFile = option.text();
        LOGGER << "--update-sex " << options.updateSexFile << std::endl;
        CommFunc::FileExist(options.updateSexFile);
        break;
    case LegacyOptionId::Chr:
        options.extractChrStart = options.extractChrEnd =
            static_cast<int>(option.integer());
        LOGGER << "--chr " << options.extractChrStart << std::endl;
        if (options.extractChrStart < 1 || options.extractChrStart > 100) {
            LOGGER.e(0, "\n --chr should be within the range from 1 to 100.\n");
        }
        break;
    case LegacyOptionId::AutosomeNum:
        options.autosomeNum = static_cast<int>(option.integer());
        LOGGER << "--autosome-num " << options.autosomeNum << std::endl;
        if (options.autosomeNum < 1 || options.autosomeNum > 100) {
            LOGGER.e(0,
                     "\n  invalid number specified after the option --autosome-num.\n");
        }
        break;
    case LegacyOptionId::Autosome:
        options.autosomeFlag = true;
        LOGGER << "--autosome" << std::endl;
        break;
    case LegacyOptionId::Extract:
        options.extractSnpFile = option.text();
        LOGGER << "--extract " << options.extractSnpFile << std::endl;
        CommFunc::FileExist(options.extractSnpFile);
        break;
    case LegacyOptionId::Exclude:
        options.excludeSnpFile = option.text();
        LOGGER << "--exclude " << options.excludeSnpFile << std::endl;
        CommFunc::FileExist(options.excludeSnpFile);
        break;
    case LegacyOptionId::ExtractSnp:
        options.extractSnpName = option.text();
        LOGGER << "--extract-snp " << options.extractSnpName << std::endl;
        break;
    case LegacyOptionId::ExcludeSnp:
        options.excludeSnpName = option.text();
        LOGGER << "--exclude-snp " << options.excludeSnpName << std::endl;
        break;
    case LegacyOptionId::ExtractRegionSnp:
        options.extractSnpName = option.text(0);
        options.extractRegionWind = static_cast<int>(option.integer(1));
        LOGGER << "--extract-region-snp " << options.extractSnpName << " "
               << options.extractRegionWind << "Kb" << std::endl;
        options.extractRegionWind *= 1000;
        if (options.extractRegionWind < 1000 || options.extractRegionWind > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExcludeRegionSnp:
        options.excludeSnpName = option.text(0);
        options.extractRegionWind = static_cast<int>(option.integer(1));
        LOGGER << "--exclude-region-snp " << options.excludeSnpName
               << options.extractRegionWind << "Kb" << std::endl;
        options.extractRegionWind *= 1000;
        if (options.extractRegionWind < 1000 || options.extractRegionWind > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExtractRegionBp:
        options.extractRegionChr = static_cast<int>(option.integer(0));
        options.extractRegionBp = static_cast<int>(option.integer(1));
        options.extractRegionWind = static_cast<int>(option.integer(2));
        LOGGER << "--extract-region-bp " << options.extractRegionChr << " "
               << options.extractRegionBp << " " << options.extractRegionWind
               << "Kb" << std::endl;
        options.extractRegionWind *= 1000;
        if (options.extractRegionWind < 1000 || options.extractRegionWind > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::ExcludeRegionBp:
        options.excludeRegionChr = static_cast<int>(option.integer(0));
        options.excludeRegionBp = static_cast<int>(option.integer(1));
        options.extractRegionWind = static_cast<int>(option.integer(2));
        LOGGER << "--exclude-region-bp " << options.excludeRegionChr << " "
               << options.excludeRegionBp << " " << options.extractRegionWind
               << "Kb" << std::endl;
        options.extractRegionWind *= 1000;
        if (options.extractRegionWind < 1000 || options.extractRegionWind > 1e8) {
            LOGGER.e(0,
                     "\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.");
        }
        break;
    case LegacyOptionId::Maf:
        options.maf = option.real();
        LOGGER << "--maf " << options.maf << std::endl;
        if (options.maf < 0 || options.maf > 0.5) {
            LOGGER.e(0, "\n  --maf should be within the range from 0 to 0.5.\n");
        }
        break;
    case LegacyOptionId::MaxMaf:
        options.maxMaf = option.real();
        LOGGER << "--max-maf " << options.maxMaf << std::endl;
        if (options.maxMaf <= 0) {
            LOGGER.e(0, "\n  --max-maf should be > 0.\n");
        }
        break;
    case LegacyOptionId::Out:
        options.out = option.text();
        LOGGER << "--out " << options.out << std::endl;
        break;
    case LegacyOptionId::FreqV1:
        options.outFreqFlag = true;
        general.threadFlag = true;
        LOGGER << "--freq-v1" << std::endl;
        break;
    case LegacyOptionId::Freq:
        options.outFreqFlag = true;
        general.threadFlag = true;
        LOGGER << "--freq" << std::endl;
        break;
    case LegacyOptionId::Ssq:
        options.outSsqFlag = true;
        LOGGER << "--ssq" << std::endl;
        break;
    case LegacyOptionId::Recode:
        options.recode = true;
        general.threadFlag = true;
        LOGGER << "--recode" << std::endl;
        break;
    case LegacyOptionId::RecodeNomiss:
        options.recodeNomiss = true;
        general.threadFlag = true;
        LOGGER << "--recode-nomiss" << std::endl;
        break;
    case LegacyOptionId::RecodeStd:
        options.recodeStd = true;
        general.threadFlag = true;
        LOGGER << "--recode-std" << std::endl;
        break;
    case LegacyOptionId::SaveRam:
        options.saveRam = true;
        LOGGER << "--save-ram" << std::endl;
        break;
    default:
        throw std::invalid_argument("unexpected legacy option id " + std::to_string(option.id));
    }
}

} // namespace cli
