# Run the full AR_Codex pipeline from the project root.

source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "00_check_existing_code.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "01_run_benchmark.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "02_run_individual_variants.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "03_analyze_individual_results.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "05_compare_all_methods.R"))
source(file.path("scripts", "chapter4", "AR_Codex", "scripts", "06_run_random_rho_experiment.R"))
