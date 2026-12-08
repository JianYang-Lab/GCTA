# Bash completion for the typed gcta64 command line.
# Source this file, or install it as /etc/bash_completion.d/gcta64.

_gcta64_commands="acat blup-snp cojo data ecojo erm fastbat fastgwa fst grm gsmr gwas-adj-pc hapmap-distance he ibc ld mbat mlma mtcojo paa pc reml simu"

_gcta64_subcommands() {
    case "$1" in
        cojo) echo "select joint cond sblup" ;;
        data) echo "make-bed freq freq-v1 freq-x recode recode-transposed sum-geno-x raw-illumina test-covar" ;;
        ecojo) echo "select blup" ;;
        fastbat) echo "gene set segment" ;;
        fastgwa) echo "lr mlm exact binary load-model" ;;
        grm) echo "build convert write merge align prune-big-k pca cutoff singleton unify subtract" ;;
        he) echo "univariate bivariate" ;;
        ld) echo "matrix blocks prune score score-multi score-region max-rsq" ;;
        mbat) echo "gene set" ;;
        mlma) echo "model loco" ;;
        pc) echo "load project" ;;
        reml) echo "univariate bivariate" ;;
        simu) echo "qt cc" ;;
        *) echo "" ;;
    esac
}

_gcta64_options() {
    local command="$1"
    local action="$2"
    local common="--help --config --out --threads --verbose --bfile --mbfile --keep --remove --extract --exclude --chr --autosome --autosome-num --maf --max-maf --update-ref-allele --update-freq"
    case "${command}:${action}" in
        grm:build)
            echo "$common --bgen --mbgen --sample --pfile --bpfile --mpfile --mbpfile --dosage-mach --dosage-mach-gz --dosage-beagle --algorithm --dominance --xchr --xchr-dc --inbred --subpopulation-file --f3-diagonal --output-format --rm-high-ld --part --sparse-cutoff --geno --dosage-call --hard-call-thresh --info --dc --update-sex --imput-rsq --update-imput-rsq"
            ;;
        grm:prune-big-k)
            echo "$common --grm --input-format --output-format --threshold --sparse --set-value"
            ;;
        grm:write)
            echo "$common --grm --mgrm --input-format --output-format --grm-cutoff --grm-adj --dc --update-sex"
            ;;
        grm:pca)
            echo "$common --grm --mgrm --input-format --grm-cutoff --pcs"
            ;;
        grm:cutoff | grm:singleton)
            echo "$common --grm --grm-cutoff --cutoff-detail"
            ;;
        grm:*)
            echo "$common --grm --mgrm --input-format --output-format"
            ;;
        reml:* | he:*)
            echo "$common --grm --mgrm --input-format --pheno --mpheno --qcovar --covar --out --threads --verbose"
            ;;
        fastgwa:*)
            echo "$common --bgen --mbgen --sample --pfile --bpfile --mpfile --mbpfile --dosage-mach --dosage-mach-gz --dosage-beagle --pheno --mpheno --qcovar --covar --grm --grm-sparse --dc --geno --info --hard-call-thresh --dosage-call --model-only --save-pheno --joint-covar --seed"
            ;;
        data:*)
            echo "$common --bgen --sample --pfile --bpfile --mpfile --mbpfile --dosage-mach --dosage-mach-gz --dosage-beagle --output-format --recode-method"
            ;;
        fst)
            echo "$common --subpopulation-file --sub-popu"
            ;;
        acat)
            echo "--help --config --gene-list --snp-list --out --out-file --max-maf --min-mac --window-bp --wind"
            ;;
        ld:*)
            echo "$common --window-kb --alpha --include-q --rsq-cutoff --adjust --ld-score --score-file --ld-score-filter"
            ;;
        simu:* | blup-snp | paa | ibc | pc:* | gwas-adj-pc | gsmr | mtcojo | erm | ecojo:* | hapmap-distance | fastbat:* | mbat:*)
            echo "$common --pheno --mpheno --qcovar --covar"
            ;;
        *)
            echo "--help --config"
            ;;
    esac
}

_gcta64() {
    local cur="${COMP_WORDS[COMP_CWORD]}"
    local prev="${COMP_WORDS[COMP_CWORD - 1]}"

    if [[ "$prev" == "--config" || "$prev" == "--out" || "$prev" == "--grm" ||
          "$prev" == "--mgrm" || "$prev" == "--bfile" || "$prev" == "--mbfile" ||
          "$prev" == "--pheno" || "$prev" == "--qcovar" || "$prev" == "--covar" ]]; then
        COMPREPLY=( $(compgen -f -- "$cur") )
        return
    fi

    if [[ "$cur" == -* ]]; then
        local command="${COMP_WORDS[1]}"
        local action=""
        if [[ ${COMP_CWORD} -gt 2 && "${COMP_WORDS[2]}" != -* ]]; then
            action="${COMP_WORDS[2]}"
        fi
        COMPREPLY=( $(compgen -W "$(_gcta64_options "$command" "$action")" -- "$cur") )
        return
    fi

    if [[ ${COMP_CWORD} -eq 1 ]]; then
        COMPREPLY=( $(compgen -W "$_gcta64_commands --help --version" -- "$cur") )
        return
    fi

    if [[ ${COMP_CWORD} -eq 2 ]]; then
        local subcommands
        subcommands="$(_gcta64_subcommands "${COMP_WORDS[1]}")"
        COMPREPLY=( $(compgen -W "$subcommands --help" -- "$cur") )
        return
    fi

    if [[ ${COMP_CWORD} -eq 3 ]]; then
        COMPREPLY=( $(compgen -f -- "$cur") )
        return
    fi

    COMPREPLY=( $(compgen -W "--help --config" -- "$cur") )
}

complete -F _gcta64 gcta64
