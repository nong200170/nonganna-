## ============================================================================
## NN-0129-3 RNA-seq statistical power analysis
## 基于真实 count 数据的负二项分布 Monte Carlo 模拟，不使用 ssizeRNA
##
## 分析目标：
## 1. 从真实 count 矩阵估计表达丰度、文库大小和基因特异性离散度；
## 2. 模拟不同样本量和 fold change 下的 RNA-seq count 数据；
## 3. 使用 edgeR::exactTest 进行两组差异表达分析；
## 4. 以 BH-FDR < 0.05 且效应方向正确作为真实阳性检出；
## 5. 估计当前 8 例/组的统计功效及达到 80% 功效所需样本量。
##
## 说明：
## 本脚本评估的是“差异表达检出功效”，不能替代机器学习模型稳定性分析、
## 内部验证或独立外部验证。
## ============================================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)
set.seed(20260717)


## ============================================================================
## 0. 路径设置
## ============================================================================

project_path <- "/data/nas1/sundangge/repair/NN-0129-3"
output_dir <- file.path(project_path, "power")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

message("输出目录：", normalizePath(output_dir, mustWork = TRUE))


## ============================================================================
## 1. 加载包
## ============================================================================

if (!requireNamespace("edgeR", quietly = TRUE)) {
  stop("edgeR 包未安装，请先通过 BiocManager 安装 edgeR。")
}

suppressPackageStartupMessages({
  library(edgeR)
})


## ============================================================================
## 2. 输入文件
## ============================================================================

input_files <- c(
  mRNA = file.path(
    project_path, "01_data", "01_NN", "lncRNA", "mRNA_count.csv"
  ),
  lncRNA = file.path(
    project_path, "01_data", "01_NN", "lncRNA", "lncRNA_count_hg38.csv"
  ),
  circRNA = file.path(
    project_path, "01_data", "01_NN", "circRNA", "circRNA_count.csv"
  ),
  miRNA = file.path(
    project_path, "01_data", "01_NN", "miRNA", "miRNA_count.csv"
  )
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0L) {
  stop(
    "以下输入文件不存在：\n",
    paste(
      paste(names(missing_files), missing_files, sep = ": "),
      collapse = "\n"
    )
  )
}


## ============================================================================
## 3. 样本信息
## ============================================================================

control_samples <- paste0("NN9N", 1:8)
mpp_samples <- paste0("NN9C", 1:8)
expected_samples <- c(control_samples, mpp_samples)

sample_group <- factor(
  c(rep("Control", 8), rep("MPP", 8)),
  levels = c("Control", "MPP")
)
names(sample_group) <- expected_samples

sample_information <- data.frame(
  sample = expected_samples,
  group = as.character(sample_group),
  stringsAsFactors = FALSE
)

write.csv(
  sample_information,
  file = "00_sample_information.csv",
  row.names = FALSE
)


## ============================================================================
## 4. 功效分析参数
## ============================================================================

## 当前每组样本量
current_n_per_group <- 8L

## 情景化 fold change
fold_change_values <- c(1.5, 2, 3)

## pi0：真实非差异特征比例；0.95 表示假设 5% 为真实差异特征
pi0_values <- 0.95

## 如需敏感性分析，可改为：
# pi0_values <- c(0.90, 0.95, 0.99)

## 每组样本量搜索网格
sample_size_grid <- c(
  4, 6, 8, 10, 12, 14, 16, 18, 20, 24, 28, 32, 40, 50, 60
)

## 正式分析建议 100 次；首次测试流程时可临时改为 10 次
simulation_repetitions <- 100L

## 为控制运行时间，每种 RNA 最多随机抽取的特征数
maximum_simulated_features <- 3000L

## 差异分析阈值
fdr_threshold <- 0.05
target_power <- 0.80

## filterByExpr 参数
minimum_count <- 5
minimum_total_count <- 10

## 离散度下限，防止数值为 0
minimum_dispersion <- 1e-8

base_seed <- 20260717L

settings <- data.frame(
  parameter = c(
    "Current sample size per group",
    "Fold-change scenarios",
    "pi0",
    "Sample-size grid",
    "Simulation repetitions",
    "Maximum simulated features",
    "FDR threshold",
    "Target power",
    "filterByExpr minimum count",
    "filterByExpr minimum total count",
    "Minimum dispersion"
  ),
  value = c(
    current_n_per_group,
    paste(fold_change_values, collapse = ", "),
    paste(pi0_values, collapse = ", "),
    paste(sample_size_grid, collapse = ", "),
    simulation_repetitions,
    maximum_simulated_features,
    fdr_threshold,
    target_power,
    minimum_count,
    minimum_total_count,
    minimum_dispersion
  ),
  stringsAsFactors = FALSE
)

write.csv(
  settings,
  file = "00_power_analysis_settings.csv",
  row.names = FALSE
)


## ============================================================================
## 5. 辅助函数：读取并标准化 count 矩阵
## ============================================================================

standardize_sample_names <- function(column_names, expected_sample_names) {
  output_names <- trimws(column_names)
  
  for (sample_name in expected_sample_names) {
    matched_columns <- grep(sample_name, output_names, fixed = TRUE)
    
    if (length(matched_columns) == 1L) {
      output_names[matched_columns] <- sample_name
    }
  }
  
  if (anyDuplicated(output_names)) {
    duplicated_names <- unique(output_names[duplicated(output_names)])
    stop(
      "标准化样本名后出现重复列名：",
      paste(duplicated_names, collapse = ", ")
    )
  }
  
  output_names
}


is_row_index_column <- function(x) {
  numeric_x <- suppressWarnings(as.numeric(as.character(x)))
  
  if (anyNA(numeric_x)) {
    return(FALSE)
  }
  
  identical_to_one_based <- all(numeric_x == seq_along(numeric_x))
  identical_to_zero_based <- all(numeric_x == seq_along(numeric_x) - 1)
  
  identical_to_one_based || identical_to_zero_based
}


choose_feature_id_column <- function(input_table, non_sample_columns) {
  if (length(non_sample_columns) == 0L) {
    stop("未找到基因或转录本 ID 列。")
  }
  
  normalized_names <- tolower(gsub("[^A-Za-z0-9]", "", non_sample_columns))
  
  preferred_names <- c(
    "geneid",
    "ensemblgeneid",
    "transcriptid",
    "circrnaid",
    "mirnaid",
    "lncrnaid",
    "featureid",
    "genename",
    "symbol",
    "circrna",
    "mirna",
    "lncrna",
    "id",
    "name"
  )
  
  for (preferred_name in preferred_names) {
    hit <- which(normalized_names == preferred_name)
    
    if (length(hit) > 0L) {
      return(non_sample_columns[hit[1]])
    }
  }
  
  non_index_columns <- non_sample_columns[
    !vapply(
      non_sample_columns,
      FUN = function(column_name) {
        is_row_index_column(input_table[[column_name]])
      },
      FUN.VALUE = logical(1)
    )
  ]
  
  if (length(non_index_columns) > 0L) {
    return(non_index_columns[1])
  }
  
  non_sample_columns[1]
}


read_count_matrix <- function(file_path, rna_type) {
  message("\n读取 ", rna_type, "：", file_path)
  
  input_table <- read.csv(
    file_path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  
  if (nrow(input_table) == 0L) {
    stop(rna_type, " 输入文件没有数据行。")
  }
  
  ## write.csv(..., row.names = TRUE) 生成的首列经常没有列名。
  ## 空列名不能安全地用于 input_table[[column_name]]，因此先补成唯一名称。
  original_column_names <- colnames(input_table)
  blank_name <- is.na(original_column_names) | !nzchar(trimws(original_column_names))
  
  if (any(blank_name)) {
    original_column_names[blank_name] <- paste0(
      "unnamed_column_",
      seq_len(sum(blank_name))
    )
  }
  
  colnames(input_table) <- make.unique(original_column_names, sep = "_")
  
  colnames(input_table) <- standardize_sample_names(
    colnames(input_table),
    expected_samples
  )
  
  missing_samples <- setdiff(expected_samples, colnames(input_table))
  
  if (length(missing_samples) > 0L) {
    stop(
      rna_type,
      " 缺少以下样本列：",
      paste(missing_samples, collapse = ", "),
      "\n当前列名为：\n",
      paste(colnames(input_table), collapse = ", ")
    )
  }
  
  non_sample_columns <- setdiff(colnames(input_table), expected_samples)
  feature_id_column <- choose_feature_id_column(input_table, non_sample_columns)
  
  if (
    length(feature_id_column) != 1L ||
    is.na(feature_id_column) ||
    !nzchar(feature_id_column) ||
    !feature_id_column %in% colnames(input_table)
  ) {
    stop(
      rna_type,
      " 未能识别有效的基因或转录本 ID 列。非样本列为：",
      paste(non_sample_columns, collapse = ", ")
    )
  }
  
  message(rna_type, " 识别到的 ID 列：", feature_id_column)
  
  feature_id <- trimws(as.character(input_table[[feature_id_column]]))
  
  if (length(feature_id) != nrow(input_table)) {
    stop(
      rna_type,
      " 的 ID 列长度与数据行数不一致：ID 数=",
      length(feature_id),
      "，数据行数=",
      nrow(input_table),
      "。"
    )
  }
  
  valid_feature <- !is.na(feature_id) & nzchar(feature_id)
  
  if (!any(valid_feature)) {
    stop(rna_type, " 识别到的 ID 列全部为空，无法建立特征行名。")
  }
  
  if (any(!valid_feature)) {
    message(rna_type, " 删除缺失 ID 的行数：", sum(!valid_feature))
  }
  
  feature_id <- feature_id[valid_feature]
  count_table <- input_table[
    valid_feature,
    expected_samples,
    drop = FALSE
  ]
  
  count_list <- lapply(
    count_table,
    FUN = function(x) {
      suppressWarnings(as.numeric(as.character(x)))
    }
  )
  
  count_matrix <- do.call(cbind, count_list)
  colnames(count_matrix) <- expected_samples
  rownames(count_matrix) <- feature_id
  
  if (anyNA(count_matrix)) {
    bad_position <- which(is.na(count_matrix), arr.ind = TRUE)
    stop(
      rna_type,
      " 中存在无法转换为数值的 count 或 NA。首个问题位于行 ",
      bad_position[1, 1],
      "、列 ",
      colnames(count_matrix)[bad_position[1, 2]],
      "。"
    )
  }
  
  if (any(count_matrix < 0)) {
    stop(rna_type, " 中存在负数，不能作为原始 count 使用。")
  }
  
  non_integer <- abs(count_matrix - round(count_matrix)) > 1e-8
  
  if (any(non_integer)) {
    warning(
      rna_type,
      " 中存在非整数，已四舍五入；请确认输入文件确实为原始 count 矩阵。"
    )
    count_matrix <- round(count_matrix)
  }
  
  storage.mode(count_matrix) <- "integer"
  raw_feature_number <- nrow(count_matrix)
  
  ## 合并重复 ID
  count_matrix <- rowsum(
    count_matrix,
    group = rownames(count_matrix),
    reorder = FALSE
  )
  unique_feature_number <- nrow(count_matrix)
  
  ## 删除所有样本均为 0 的特征
  count_matrix <- count_matrix[
    rowSums(count_matrix) > 0,
    ,
    drop = FALSE
  ]
  
  list(
    counts = count_matrix,
    feature_id_column = feature_id_column,
    raw_feature_number = raw_feature_number,
    unique_feature_number = unique_feature_number,
    nonzero_feature_number = nrow(count_matrix)
  )
}


## ============================================================================
## 6. 从真实数据估计模拟参数
## ============================================================================

estimate_simulation_parameters <- function(count_matrix, rna_type, type_index) {
  group <- sample_group[colnames(count_matrix)]
  group <- factor(group, levels = c("Control", "MPP"))
  
  if (anyNA(group)) {
    stop(rna_type, " 的样本分组匹配失败。")
  }
  
  dge <- DGEList(counts = count_matrix, group = group)
  
  keep <- filterByExpr(
    dge,
    group = group,
    min.count = minimum_count,
    min.total.count = minimum_total_count
  )
  
  if (sum(keep) < 20L) {
    stop(rna_type, " 过滤后特征数少于 20，无法进行稳定模拟。")
  }
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  
  design <- model.matrix(~ group)
  dge <- estimateDisp(dge, design = design, robust = TRUE)
  
  dispersion <- dge$tagwise.dispersion
  
  if (is.null(dispersion) || length(dispersion) != nrow(dge)) {
    dispersion <- rep(dge$common.dispersion, nrow(dge))
  }
  
  dispersion <- pmax(as.numeric(dispersion), minimum_dispersion)
  
  effective_library_size <- dge$samples$lib.size * dge$samples$norm.factors
  reference_library_size <- median(effective_library_size)
  library_size_factors <- effective_library_size / reference_library_size
  
  ## 将真实 count 换算到相同参考文库大小后，使用全部样本均值作为丰度分布
  normalized_count_matrix <- sweep(
    dge$counts,
    MARGIN = 2,
    STATS = library_size_factors,
    FUN = "/"
  )
  
  baseline_mean <- rowMeans(normalized_count_matrix)
  
  valid_parameter <-
    is.finite(baseline_mean) &
    baseline_mean > 0 &
    is.finite(dispersion) &
    dispersion > 0
  
  baseline_mean <- baseline_mean[valid_parameter]
  dispersion <- dispersion[valid_parameter]
  feature_id <- rownames(dge)[valid_parameter]
  
  if (length(feature_id) < 20L) {
    stop(rna_type, " 可用于模拟的有效特征数少于 20。")
  }
  
  ## 特征过多时固定随机抽样，确保各样本量和 FC 情景使用同一批特征
  if (length(feature_id) > maximum_simulated_features) {
    set.seed(base_seed + type_index * 1000L)
    selected_index <- sample(
      seq_along(feature_id),
      size = maximum_simulated_features,
      replace = FALSE
    )
    
    baseline_mean <- baseline_mean[selected_index]
    dispersion <- dispersion[selected_index]
    feature_id <- feature_id[selected_index]
  }
  
  parameter_table <- data.frame(
    RNA_type = rna_type,
    feature_id = feature_id,
    baseline_mean_count = baseline_mean,
    dispersion = dispersion,
    biological_coefficient_of_variation = sqrt(dispersion),
    stringsAsFactors = FALSE
  )
  
  write.csv(
    parameter_table,
    file = paste0("02_", rna_type, "_simulation_parameters.csv"),
    row.names = FALSE
  )
  
  library_size_table <- data.frame(
    RNA_type = rna_type,
    sample = colnames(dge$counts),
    group = as.character(group),
    filtered_library_size = dge$samples$lib.size,
    TMM_normalization_factor = dge$samples$norm.factors,
    effective_library_size = effective_library_size,
    library_size_factor = library_size_factors,
    stringsAsFactors = FALSE
  )
  
  write.csv(
    library_size_table,
    file = paste0("02_", rna_type, "_library_size_parameters.csv"),
    row.names = FALSE
  )
  
  list(
    baseline_mean = baseline_mean,
    dispersion = dispersion,
    library_size_factors = library_size_factors,
    features_after_filtering = sum(keep),
    features_used_for_simulation = length(feature_id),
    effective_library_size = effective_library_size
  )
}


## ============================================================================
## 7. 单次 Monte Carlo 模拟
## ============================================================================

simulate_one_dataset <- function(
    baseline_mean,
    dispersion,
    library_size_factor_pool,
    n_per_group,
    fold_change,
    pi0,
    simulation_seed) {
  
  set.seed(simulation_seed)
  
  feature_number <- length(baseline_mean)
  true_de_number <- max(2L, round(feature_number * (1 - pi0)))
  
  true_de_index <- sample(
    seq_len(feature_number),
    size = true_de_number,
    replace = FALSE
  )
  
  true_log2fc <- rep(0, feature_number)
  
  ## 尽量保持上、下调数量平衡
  de_direction <- rep(c(1, -1), length.out = true_de_number)
  de_direction <- sample(de_direction, true_de_number, replace = FALSE)
  
  true_log2fc[true_de_index] <- de_direction * log2(fold_change)
  
  group <- factor(
    rep(c("Control", "MPP"), each = n_per_group),
    levels = c("Control", "MPP")
  )
  
  sample_number <- length(group)
  
  simulated_library_factors <- sample(
    library_size_factor_pool,
    size = sample_number,
    replace = TRUE
  )
  simulated_library_factors <-
    simulated_library_factors / median(simulated_library_factors)
  
  expected_count_matrix <- outer(
    baseline_mean,
    simulated_library_factors
  )
  
  mpp_columns <- which(group == "MPP")
  expected_count_matrix[, mpp_columns] <- sweep(
    expected_count_matrix[, mpp_columns, drop = FALSE],
    MARGIN = 1,
    STATS = 2^true_log2fc,
    FUN = "*"
  )
  
  negative_binomial_size <- 1 / dispersion
  
  simulated_count_matrix <- matrix(
    rnbinom(
      n = length(expected_count_matrix),
      mu = as.vector(expected_count_matrix),
      size = rep(negative_binomial_size, times = sample_number)
    ),
    nrow = feature_number,
    ncol = sample_number
  )
  
  rownames(simulated_count_matrix) <- paste0(
    "Feature_", seq_len(feature_number)
  )
  colnames(simulated_count_matrix) <- paste0(
    rep(c("Control", "MPP"), each = n_per_group),
    "_",
    rep(seq_len(n_per_group), times = 2)
  )
  
  dge_simulated <- DGEList(
    counts = simulated_count_matrix,
    group = group
  )
  
  keep_simulated <- filterByExpr(
    dge_simulated,
    group = group,
    min.count = minimum_count,
    min.total.count = minimum_total_count
  )
  
  p_value <- rep(1, feature_number)
  adjusted_p_value <- rep(1, feature_number)
  estimated_log2fc <- rep(0, feature_number)
  
  if (sum(keep_simulated) >= 10L) {
    dge_test <- dge_simulated[
      keep_simulated,
      ,
      keep.lib.sizes = FALSE
    ]
    dge_test <- calcNormFactors(dge_test, method = "TMM")
    
    test_result <- tryCatch(
      exactTest(
        dge_test,
        pair = c("Control", "MPP"),
        dispersion = dispersion[keep_simulated]
      ),
      error = function(e) {
        warning("单次 exactTest 失败：", conditionMessage(e))
        NULL
      }
    )
    
    if (!is.null(test_result)) {
      p_value[keep_simulated] <- test_result$table$PValue
      adjusted_p_value[keep_simulated] <- p.adjust(
        test_result$table$PValue,
        method = "BH"
      )
      estimated_log2fc[keep_simulated] <- test_result$table$logFC
    }
  }
  
  significant_feature <- adjusted_p_value < fdr_threshold
  
  true_de_status <- rep(FALSE, feature_number)
  true_de_status[true_de_index] <- TRUE
  
  correct_direction <- sign(estimated_log2fc) == sign(true_log2fc)
  true_positive <- significant_feature & true_de_status & correct_direction
  
  ## 在“FDR显著且方向正确”为成功标准时，其余显著发现均视为错误发现
  false_discovery <- significant_feature & !true_positive
  
  discovery_number <- sum(significant_feature)
  statistical_power <- sum(true_positive) / true_de_number
  
  empirical_fdr <- if (discovery_number == 0L) {
    0
  } else {
    sum(false_discovery) / discovery_number
  }
  
  data.frame(
    n_per_group = n_per_group,
    fold_change = fold_change,
    pi0 = pi0,
    true_DE_number = true_de_number,
    tested_feature_number = sum(keep_simulated),
    discovery_number = discovery_number,
    true_positive_number = sum(true_positive),
    false_discovery_number = sum(false_discovery),
    statistical_power = statistical_power,
    empirical_FDR = empirical_fdr,
    stringsAsFactors = FALSE
  )
}


## ============================================================================
## 8. 运行全部 RNA 类型
## ============================================================================

raw_result_list <- list()
qc_result_list <- list()

result_index <- 1L
qc_index <- 1L

for (type_index in seq_along(input_files)) {
  rna_type <- names(input_files)[type_index]
  
  message("\n============================================================")
  message("开始分析：", rna_type)
  message("============================================================")
  
  imported_data <- read_count_matrix(
    file_path = input_files[[type_index]],
    rna_type = rna_type
  )
  
  simulation_parameter <- estimate_simulation_parameters(
    count_matrix = imported_data$counts,
    rna_type = rna_type,
    type_index = type_index
  )
  
  qc_result_list[[qc_index]] <- data.frame(
    RNA_type = rna_type,
    input_file = input_files[[type_index]],
    selected_ID_column = imported_data$feature_id_column,
    raw_feature_number = imported_data$raw_feature_number,
    unique_feature_number = imported_data$unique_feature_number,
    nonzero_feature_number = imported_data$nonzero_feature_number,
    features_after_filtering = simulation_parameter$features_after_filtering,
    features_used_for_simulation =
      simulation_parameter$features_used_for_simulation,
    median_effective_library_size = median(
      simulation_parameter$effective_library_size,
      na.rm = TRUE
    ),
    median_baseline_count = median(
      simulation_parameter$baseline_mean,
      na.rm = TRUE
    ),
    median_dispersion = median(
      simulation_parameter$dispersion,
      na.rm = TRUE
    ),
    median_BCV = median(
      sqrt(simulation_parameter$dispersion),
      na.rm = TRUE
    ),
    stringsAsFactors = FALSE
  )
  qc_index <- qc_index + 1L
  
  for (pi0_index in seq_along(pi0_values)) {
    pi0 <- pi0_values[pi0_index]
    
    for (fc_index in seq_along(fold_change_values)) {
      fold_change <- fold_change_values[fc_index]
      
      for (n_index in seq_along(sample_size_grid)) {
        n_per_group <- sample_size_grid[n_index]
        
        message(
          rna_type,
          " | FC=", fold_change,
          " | pi0=", pi0,
          " | n=", n_per_group
        )
        
        for (simulation_rep in seq_len(simulation_repetitions)) {
          simulation_seed <-
            base_seed +
            type_index * 1000000L +
            pi0_index * 100000L +
            fc_index * 10000L +
            n_index * 100L +
            simulation_rep
          
          one_result <- simulate_one_dataset(
            baseline_mean = simulation_parameter$baseline_mean,
            dispersion = simulation_parameter$dispersion,
            library_size_factor_pool =
              simulation_parameter$library_size_factors,
            n_per_group = n_per_group,
            fold_change = fold_change,
            pi0 = pi0,
            simulation_seed = simulation_seed
          )
          
          one_result$RNA_type <- rna_type
          one_result$simulation_repetition <- simulation_rep
          one_result$simulation_seed <- simulation_seed
          
          raw_result_list[[result_index]] <- one_result
          result_index <- result_index + 1L
        }
      }
    }
  }
  
  ## 每完成一种 RNA 类型即保存一次，防止长时间运行中断后结果丢失
  current_raw_result <- do.call(rbind, raw_result_list)
  current_qc_result <- do.call(rbind, qc_result_list)
  
  write.csv(
    current_raw_result,
    file = "03_power_simulation_raw_results_checkpoint.csv",
    row.names = FALSE
  )
  write.csv(
    current_qc_result,
    file = "01_input_and_parameter_summary_checkpoint.csv",
    row.names = FALSE
  )
  
  message(rna_type, " 分析完成。")
}


## ============================================================================
## 9. 整理和保存原始模拟结果
## ============================================================================

if (length(raw_result_list) == 0L) {
  stop("未生成任何模拟结果。")
}

qc_summary <- do.call(rbind, qc_result_list)
raw_results <- do.call(rbind, raw_result_list)
rownames(qc_summary) <- NULL
rownames(raw_results) <- NULL

raw_results <- raw_results[
  ,
  c(
    "RNA_type",
    "fold_change",
    "pi0",
    "n_per_group",
    "simulation_repetition",
    "simulation_seed",
    "true_DE_number",
    "tested_feature_number",
    "discovery_number",
    "true_positive_number",
    "false_discovery_number",
    "statistical_power",
    "empirical_FDR"
  ),
  drop = FALSE
]

write.csv(
  qc_summary,
  file = "01_input_and_parameter_summary.csv",
  row.names = FALSE
)

write.csv(
  raw_results,
  file = "03_power_simulation_raw_results.csv",
  row.names = FALSE
)


## ============================================================================
## 10. 汇总各模拟情景
## ============================================================================

result_split <- split(
  raw_results,
  list(
    raw_results$RNA_type,
    raw_results$fold_change,
    raw_results$pi0,
    raw_results$n_per_group
  ),
  drop = TRUE
)

summary_results <- do.call(
  rbind,
  lapply(
    result_split,
    FUN = function(current_data) {
      data.frame(
        RNA_type = current_data$RNA_type[1],
        fold_change = current_data$fold_change[1],
        pi0 = current_data$pi0[1],
        n_per_group = current_data$n_per_group[1],
        simulation_number = nrow(current_data),
        power_mean = mean(current_data$statistical_power, na.rm = TRUE),
        power_median = median(current_data$statistical_power, na.rm = TRUE),
        power_SD = sd(current_data$statistical_power, na.rm = TRUE),
        power_2.5_percentile = unname(
          quantile(
            current_data$statistical_power,
            probs = 0.025,
            na.rm = TRUE
          )
        ),
        power_97.5_percentile = unname(
          quantile(
            current_data$statistical_power,
            probs = 0.975,
            na.rm = TRUE
          )
        ),
        empirical_FDR_mean = mean(current_data$empirical_FDR, na.rm = TRUE),
        empirical_FDR_median = median(
          current_data$empirical_FDR,
          na.rm = TRUE
        ),
        mean_discovery_number = mean(
          current_data$discovery_number,
          na.rm = TRUE
        ),
        stringsAsFactors = FALSE
      )
    }
  )
)

rownames(summary_results) <- NULL
summary_results <- summary_results[
  order(
    summary_results$RNA_type,
    summary_results$pi0,
    summary_results$fold_change,
    summary_results$n_per_group
  ),
  ,
  drop = FALSE
]

write.csv(
  summary_results,
  file = "04_power_summary_by_scenario.csv",
  row.names = FALSE
)


## ============================================================================
## 11. 提取当前 8 例/组的统计功效
## ============================================================================

current_sample_size_result <- summary_results[
  summary_results$n_per_group == current_n_per_group,
  ,
  drop = FALSE
]

write.csv(
  current_sample_size_result,
  file = "05_current_n8_per_group_power.csv",
  row.names = FALSE
)


## ============================================================================
## 12. 估计达到 80% 功效所需样本量
## ============================================================================

required_n_split <- split(
  summary_results,
  list(
    summary_results$RNA_type,
    summary_results$fold_change,
    summary_results$pi0
  ),
  drop = TRUE
)

required_sample_size <- do.call(
  rbind,
  lapply(
    required_n_split,
    FUN = function(current_data) {
      current_data <- current_data[
        order(current_data$n_per_group),
        ,
        drop = FALSE
      ]
      
      target_rows <- which(current_data$power_mean >= target_power)
      
      if (length(target_rows) == 0L) {
        required_n <- NA_real_
        power_at_required_n <- NA_real_
        fdr_at_required_n <- NA_real_
        interpretation <- paste0(">", max(sample_size_grid), " per group")
      } else {
        first_target_row <- target_rows[1]
        required_n <- current_data$n_per_group[first_target_row]
        power_at_required_n <- current_data$power_mean[first_target_row]
        fdr_at_required_n <- current_data$empirical_FDR_mean[first_target_row]
        interpretation <- paste0(required_n, " per group")
      }
      
      current_n_row <- which(
        current_data$n_per_group == current_n_per_group
      )
      
      power_at_current_n <- if (length(current_n_row) == 0L) {
        NA_real_
      } else {
        current_data$power_mean[current_n_row[1]]
      }
      
      data.frame(
        RNA_type = current_data$RNA_type[1],
        fold_change = current_data$fold_change[1],
        pi0 = current_data$pi0[1],
        current_n_per_group = current_n_per_group,
        power_at_current_n = power_at_current_n,
        target_power = target_power,
        required_n_per_group = required_n,
        required_n_interpretation = interpretation,
        power_at_required_n = power_at_required_n,
        empirical_FDR_at_required_n = fdr_at_required_n,
        stringsAsFactors = FALSE
      )
    }
  )
)

rownames(required_sample_size) <- NULL
required_sample_size <- required_sample_size[
  order(
    required_sample_size$RNA_type,
    required_sample_size$pi0,
    required_sample_size$fold_change
  ),
  ,
  drop = FALSE
]

write.csv(
  required_sample_size,
  file = "06_required_sample_size_for_80percent_power.csv",
  row.names = FALSE
)


## ============================================================================
## 13. 绘制功效曲线
## ============================================================================

pdf(
  file = "07_power_curves.pdf",
  width = 8,
  height = 6,
  onefile = TRUE
)

## PNG版本：每种RNA类型单独保存一张图片
for (rna_type in unique(summary_results$RNA_type)) {
  
  plot_data <- summary_results[
    summary_results$RNA_type == rna_type &
      summary_results$pi0 == pi0_values[1],
    ,
    drop = FALSE
  ]
  
  png(
    filename = paste0(
      "07_power_curves_",
      rna_type,
      ".png"
    ),
    width = 2400,
    height = 1800,
    res = 300
  )
  
  plot(
    NA,
    xlim = range(sample_size_grid),
    ylim = c(0, 1),
    xlab = "Sample size per group",
    ylab = "Statistical power",
    main = paste0(
      rna_type,
      " power analysis; pi0 = ",
      pi0_values[1]
    ),
    xaxt = "n"
  )
  
  axis(
    side = 1,
    at = sample_size_grid
  )
  
  ## 80%统计功效水平线
  abline(
    h = target_power,
    lty = 2
  )
  
  ## 当前每组8例的竖线
  abline(
    v = current_n_per_group,
    lty = 3
  )
  
  for (fc_index in seq_along(fold_change_values)) {
    
    fold_change <- fold_change_values[fc_index]
    
    fc_data <- plot_data[
      plot_data$fold_change == fold_change,
      ,
      drop = FALSE
    ]
    
    fc_data <- fc_data[
      order(fc_data$n_per_group),
      ,
      drop = FALSE
    ]
    
    lines(
      fc_data$n_per_group,
      fc_data$power_mean,
      type = "b",
      pch = fc_index,
      lty = fc_index
    )
  }
  
  legend(
    "bottomright",
    legend = paste0(
      "FC = ",
      fold_change_values
    ),
    pch = seq_along(fold_change_values),
    lty = seq_along(fold_change_values),
    bty = "n"
  )
  
  mtext(
    paste0(
      "Horizontal dashed line: 80% power; ",
      "vertical dotted line: current n = 8"
    ),
    side = 3,
    line = 0.2,
    cex = 0.8
  )
  
  dev.off()
}

for (rna_type in unique(summary_results$RNA_type)) {
  for (current_pi0 in unique(summary_results$pi0)) {
    plot_data <- summary_results[
      summary_results$RNA_type == rna_type &
        summary_results$pi0 == current_pi0,
      ,
      drop = FALSE
    ]
    
    plot(
      NA,
      xlim = range(sample_size_grid),
      ylim = c(0, 1),
      xlab = "Sample size per group",
      ylab = "Statistical power",
      main = paste0(rna_type, " power analysis; pi0 = ", current_pi0),
      xaxt = "n"
    )
    
    axis(side = 1, at = sample_size_grid)
    abline(h = target_power, lty = 2)
    abline(v = current_n_per_group, lty = 3)
    
    for (fc_index in seq_along(fold_change_values)) {
      fold_change <- fold_change_values[fc_index]
      fc_data <- plot_data[
        plot_data$fold_change == fold_change,
        ,
        drop = FALSE
      ]
      fc_data <- fc_data[order(fc_data$n_per_group), , drop = FALSE]
      
      lines(
        fc_data$n_per_group,
        fc_data$power_mean,
        type = "b",
        pch = fc_index,
        lty = fc_index
      )
    }
    
    legend(
      "bottomright",
      legend = paste0("FC = ", fold_change_values),
      pch = seq_along(fold_change_values),
      lty = seq_along(fold_change_values),
      bty = "n"
    )
    
    mtext(
      paste0(
        "Horizontal dashed line: 80% power; ",
        "vertical dotted line: current n = 8"
      ),
      side = 3,
      line = 0.2,
      cex = 0.8
    )
  }
}

dev.off()


## ============================================================================
## 14. 保存对象和软件环境
## ============================================================================

saveRDS(
  list(
    settings = settings,
    QC_summary = qc_summary,
    raw_results = raw_results,
    summary_results = summary_results,
    current_n8_results = current_sample_size_result,
    required_sample_size = required_sample_size
  ),
  file = "08_power_analysis_results.rds"
)

writeLines(
  capture.output(sessionInfo()),
  con = "99_sessionInfo.txt"
)

message("\n============================================================")
message("统计功效分析完成。")
message("当前 8 例/组结果：05_current_n8_per_group_power.csv")
message("80% 功效所需样本量：06_required_sample_size_for_80percent_power.csv")
message("功效曲线：07_power_curves.pdf")
message("============================================================")


## ======================================================================
## 生成补充表S1
## 当前n=8/组的统计功效 + 达到80%功效所需样本量
## ======================================================================

power_file <- "05_current_n8_per_group_power.csv"
sample_size_file <- "06_required_sample_size_for_80percent_power.csv"

if (!file.exists(power_file)) {
  stop("未找到文件：", power_file)
}

if (!file.exists(sample_size_file)) {
  stop("未找到文件：", sample_size_file)
}

power_data <- read.csv(
  power_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

sample_size_data <- read.csv(
  sample_size_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

## 规定展示顺序
rna_order <- c(
  "mRNA",
  "lncRNA",
  "circRNA",
  "miRNA"
)

fc_order <- c(
  1.5,
  2,
  3
)

## 检查结果是否完整
expected_number <- length(rna_order) * length(fc_order)

if (nrow(power_data) != expected_number) {
  warning(
    "当前功效结果共有 ",
    nrow(power_data),
    " 行，预期为 ",
    expected_number,
    " 行，请检查结果是否完整。"
  )
}

if (nrow(sample_size_data) != expected_number) {
  warning(
    "样本量结果共有 ",
    nrow(sample_size_data),
    " 行，预期为 ",
    expected_number,
    " 行，请检查结果是否完整。"
  )
}

## 初始化补充表
supplementary_table <- data.frame(
  `RNA type` = rna_order,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

for (fc in fc_order) {
  
  ## 当前n=8/组的功效结果
  current_power <- power_data[
    abs(power_data$fold_change - fc) < 1e-8,
    ,
    drop = FALSE
  ]
  
  current_power <- current_power[
    match(rna_order, current_power$RNA_type),
    ,
    drop = FALSE
  ]
  
  ## 采用：
  ## 平均功效（第2.5百分位数–第97.5百分位数）
  power_text <- sprintf(
    "%.1f%% (%.1f%%–%.1f%%)",
    current_power$power_mean * 100,
    current_power$power_2.5_percentile * 100,
    current_power$power_97.5_percentile * 100
  )
  
  power_column_name <- paste0(
    "Power at n=8/group, FC=",
    fc,
    ", mean (2.5th–97.5th percentile)"
  )
  
  supplementary_table[[power_column_name]] <- power_text
  
  ## 达到80%功效所需样本量
  current_required_n <- sample_size_data[
    abs(sample_size_data$fold_change - fc) < 1e-8,
    ,
    drop = FALSE
  ]
  
  current_required_n <- current_required_n[
    match(rna_order, current_required_n$RNA_type),
    ,
    drop = FALSE
  ]
  
  required_n_text <- ifelse(
    is.na(current_required_n$required_n_per_group),
    gsub(
      " per group",
      "",
      current_required_n$required_n_interpretation,
      fixed = TRUE
    ),
    as.character(
      as.integer(current_required_n$required_n_per_group)
    )
  )
  
  required_n_column_name <- paste0(
    "Required n/group for 80% power, FC=",
    fc
  )
  
  supplementary_table[[required_n_column_name]] <-
    required_n_text
}

## 调整列顺序：
## 每个FC下先展示当前功效，再展示目标样本量
desired_columns <- c(
  "RNA type",
  "Power at n=8/group, FC=1.5, mean (2.5th–97.5th percentile)",
  "Required n/group for 80% power, FC=1.5",
  "Power at n=8/group, FC=2, mean (2.5th–97.5th percentile)",
  "Required n/group for 80% power, FC=2",
  "Power at n=8/group, FC=3, mean (2.5th–97.5th percentile)",
  "Required n/group for 80% power, FC=3"
)

supplementary_table <- supplementary_table[
  ,
  desired_columns,
  drop = FALSE
]

write.csv(
  supplementary_table,
  file = "09_Supplementary_Table_S1_power_summary.csv",
  row.names = FALSE,
  fileEncoding = "UTF-8"
)

print(supplementary_table)

message(
  "\n补充表已生成：",
  "09_Supplementary_Table_S1_power_summary.csv"
)