#compdef gcta64
# Zsh completion for the typed gcta64 command line.
# Install by adding scripts/completions to $fpath, then run compinit.

_gcta64_commands=(
    'acat:ACAT gene-based aggregation'
    'blup-snp:Predict SNP effects from individual BLUPs'
    'cojo:COJO conditional and joint analysis'
    'data:Genotype conversion, frequency and raw-data tools'
    'ecojo:Expression conditional and joint analysis'
    'erm:Expression relationship matrix'
    'fastbat:fastBAT gene-based and set-based tests'
    'fastgwa:fastGWA genome-wide association analyses'
    'fst:Fst between subpopulations'
    'grm:GRM construction and input operations'
    'gsmr:GSMR Mendelian randomization'
    'gwas-adj-pc:PC adjustment of GWAS summary statistics'
    'hapmap-distance:HapMap genetic-distance conversion'
    'he:HE regression'
    'ibc:Inbreeding coefficients'
    'ld:LD blocks, pruning, scores and matrices'
    'mbat:mBAT-combo gene-based and set-based tests'
    'mlma:Mixed model association analyses'
    'mtcojo:Multi-trait COJO'
    'paa:Proportion of ancestral alleles'
    'pc:SNP loadings and sample projection'
    'reml:REML variance-component estimation'
    'simu:GWAS simulation'
)

_gcta64_actions() {
    case "$1" in
        cojo) _values 'cojo action' select joint cond sblup ;;
        data) _values 'data action' make-bed freq freq-v1 freq-x recode recode-transposed sum-geno-x raw-illumina test-covar ;;
        ecojo) _values 'ecojo action' select blup ;;
        fastbat) _values 'fastbat action' gene set segment ;;
        fastgwa) _values 'fastgwa action' lr mlm exact binary load-model ;;
        grm) _values 'grm action' build convert write merge align prune-big-k pca cutoff singleton unify subtract ;;
        he) _values 'he action' univariate bivariate ;;
        ld) _values 'ld action' matrix blocks prune score score-multi score-region max-rsq ;;
        mbat) _values 'mbat action' gene set ;;
        mlma) _values 'mlma action' model loco ;;
        pc) _values 'pc action' load project ;;
        reml) _values 'reml action' univariate bivariate ;;
        simu) _values 'simu action' qt cc ;;
    esac
}

_gcta64() {
    local context state line
    typeset -A opt_args

    _arguments -C \
        '(-h --help)'{-h,--help}'[Show the command list and exit]' \
        '(-V --version)'{-V,--version}'[Print the version and exit]' \
        '--config[Read options from an INI/TOML configuration file]:file:_files' \
        '1:command:->command' \
        '*::argument:->argument'

    case "$state" in
        command)
            _describe -t commands 'gcta64 command' _gcta64_commands
            ;;
        argument)
            case "$words[1]" in
                acat)
                    _arguments \
                        '--gene-list[Gene list file]:file:_files' \
                        '--snp-list[Summary SNP list file]:file:_files' \
                        '(--out-file)--out[Exact output CSV file name]:file:_files' \
                        '(--out)--out-file[Exact output CSV file name]:file:_files' \
                        '--max-maf[Aggregate only SNPs at or below this AF]:value:' \
                        '--min-mac[Minimum minor allele count]:count:' \
                        '(--wind)--window-bp[Gene extension in base pairs]:bp:' \
                        '(--window-bp)--wind[Gene extension in base pairs]:bp:' \
                        '--help[Show this help]' \
                        '--config[Read options from an INI/TOML configuration file]:file:_files'
                    ;;
                fst)
                    _arguments \
                        '(--sub-popu)--subpopulation-file[Subpopulation file]:file:_files' \
                        '(--subpopulation-file)--sub-popu[Subpopulation file]:file:_files' \
                        '--bfile[PLINK binary fileset prefix]:prefix:_files' \
                        '--out[Output prefix]:prefix:_files' \
                        '--threads[Number of threads]:threads:' \
                        '--help[Show this help]' \
                        '--config[Read options from an INI/TOML configuration file]:file:_files'
                    ;;
                *)
                    case "$words[1]" in
                        cojo|data|ecojo|fastbat|fastgwa|grm|he|ld|mbat|mlma|pc|reml|simu)
                            _gcta64_actions "$words[1]"
                            ;;
                    esac
                    _arguments \
                        '--help[Show this help]' \
                        '--config[Read options from an INI/TOML configuration file]:file:_files' \
                        '--out[Output prefix]:prefix:_files' \
                        '--threads[Number of threads]:threads:' \
                        '*:file:_files'
                    ;;
            esac
            ;;
    esac
}

if [[ ${ZSH_EVAL_CONTEXT} == *:file ]]; then
    # Sourced from a shell startup file: register the function explicitly.
    if (( $+functions[compdef] )); then
        compdef _gcta64 gcta64
    fi
else
    _gcta64 "$@"
fi
