## ============================================================================
## NN-0129-3 mRNA sample-level quality control
##
## 分析内容：
## 1. 基于count矩阵统计每个样本的文库计数和检测基因数
## 2. 对mRNA count进行VST转换
## 3. 计算样本间Pearson相关系数并绘制热图
## 4. 基于1-Pearson correlation进行层次聚类
## 5. 筛查与其他样本相关性相对较低的可疑样本
##
## 注意：
## 这里的total counts表示分配到基因的count总和，
## 不能等同于FASTQ层面的raw reads或clean reads数量。
## ============================================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)
options(bitmapType = "cairo")

set.seed(20260719)


## ============================================================================
## 0. 路径设置
## ============================================================================

project_path <- "/data/nas1/sundangge/repair/NN-0129-3"

output_dir <- file.path(
  project_path,
  "sample_QC"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

setwd(output_dir)

message(
  "输出目录：",
  normalizePath(
    output_dir,
    mustWork = TRUE
  )
)


## ============================================================================
## 1. 加载R包
## ============================================================================

required_packages <- c(
  "DESeq2",
  "dplyr",
  "tidyr",
  "ggplot2",
  "pheatmap"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    quietly = TRUE,
    FUN.VALUE = logical(1)
  )
]

if (length(missing_packages) > 0) {
  stop(
    "以下R包尚未安装：",
    paste(
      missing_packages,
      collapse = ", "
    )
  )
}

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(pheatmap)
})


## ============================================================================
## 2. 读取mRNA count矩阵
## ============================================================================

count_file <- file.path(
  project_path,
  "01_data",
  "01_NN",
  "lncRNA",
  "mRNA_count.csv"
)

if (!file.exists(count_file)) {
  stop(
    "未找到mRNA count矩阵：",
    count_file
  )
}

mrna_count <- read.csv(
  count_file,
  row.names = 1,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

mrna_count <- as.matrix(
  mrna_count
)

suppressWarnings(
  storage.mode(mrna_count) <- "numeric"
)

if (anyNA(mrna_count)) {
  stop(
    "mRNA count矩阵中存在NA或无法转换为数值的内容。"
  )
}

if (any(mrna_count < 0)) {
  stop(
    "mRNA count矩阵中存在负数。"
  )
}

## DESeq2要求整数count
non_integer <- abs(
  mrna_count - round(mrna_count)
) > 1e-8

if (any(non_integer)) {
  
  warning(
    "count矩阵中存在非整数，已进行四舍五入；",
    "请确认输入文件确实为原始count矩阵。"
  )
  
  mrna_count <- round(
    mrna_count
  )
}

## 合并重复基因
if (anyDuplicated(rownames(mrna_count))) {
  
  message(
    "检测到重复基因ID，按基因ID合并count。"
  )
  
  mrna_count <- rowsum(
    mrna_count,
    group = rownames(mrna_count),
    reorder = FALSE
  )
}

raw_gene_number <- nrow(
  mrna_count
)

## 删除所有样本均为0的基因
mrna_count <- mrna_count[
  rowSums(mrna_count) > 0,
  ,
  drop = FALSE
]

nonzero_gene_number <- nrow(
  mrna_count
)

message(
  "原始基因数：",
  raw_gene_number
)

message(
  "去除全零基因后基因数：",
  nonzero_gene_number
)

message(
  "样本数：",
  ncol(mrna_count)
)


## ============================================================================
## 3. 构建样本分组信息
## ============================================================================

sample_names <- colnames(
  mrna_count
)

sample_group <- dplyr::case_when(
  
  grepl(
    "^NN9N",
    sample_names,
    ignore.case = TRUE
  ) ~ "Control",
  
  grepl(
    "^NN9C",
    sample_names,
    ignore.case = TRUE
  ) ~ "MPP",
  
  TRUE ~ NA_character_
)

sample_information <- data.frame(
  sample = sample_names,
  group = sample_group,
  stringsAsFactors = FALSE
)

if (anyNA(sample_information$group)) {
  
  stop(
    "以下样本无法根据NN9N/NN9C识别分组：",
    paste(
      sample_information$sample[
        is.na(sample_information$group)
      ],
      collapse = ", "
    )
  )
}

sample_information$group <- factor(
  sample_information$group,
  levels = c(
    "Control",
    "MPP"
  )
)

rownames(sample_information) <-
  sample_information$sample

write.csv(
  sample_information,
  file = "01_sample_information.csv",
  row.names = FALSE
)

message("\n样本分组：")

print(
  table(sample_information$group)
)


## ============================================================================
## 4. 计算count-based样本质量指标
## ============================================================================

## 原始count总量
raw_total_counts <- colSums(
  mrna_count
)

## 不同阈值下检测到的基因数
detected_genes_count_gt0 <- colSums(
  mrna_count > 0
)

detected_genes_count_ge5 <- colSums(
  mrna_count >= 5
)

detected_genes_count_ge10 <- colSums(
  mrna_count >= 10
)

zero_count_gene_number <- colSums(
  mrna_count == 0
)

zero_count_gene_proportion <- (
  zero_count_gene_number /
    nrow(mrna_count)
)

## PCA和相关分析使用的低表达过滤标准
keep_gene <- rowSums(
  mrna_count
) >= 10

filtered_count <- mrna_count[
  keep_gene,
  ,
  drop = FALSE
]

filtered_gene_number <- nrow(
  filtered_count
)

filtered_total_counts <- colSums(
  filtered_count
)

filtered_count_proportion <- (
  filtered_total_counts /
    raw_total_counts
)

sample_qc_metrics <- data.frame(
  sample = sample_names,
  group = as.character(
    sample_information[
      sample_names,
      "group"
    ]
  ),
  total_assigned_counts = as.numeric(
    raw_total_counts
  ),
  filtered_total_counts = as.numeric(
    filtered_total_counts
  ),
  retained_count_proportion = as.numeric(
    filtered_count_proportion
  ),
  detected_genes_count_gt0 = as.numeric(
    detected_genes_count_gt0
  ),
  detected_genes_count_ge5 = as.numeric(
    detected_genes_count_ge5
  ),
  detected_genes_count_ge10 = as.numeric(
    detected_genes_count_ge10
  ),
  zero_count_gene_number = as.numeric(
    zero_count_gene_number
  ),
  zero_count_gene_proportion = as.numeric(
    zero_count_gene_proportion
  ),
  stringsAsFactors = FALSE
)

write.csv(
  sample_qc_metrics,
  file = "02_count_based_sample_QC_metrics.csv",
  row.names = FALSE
)

count_filter_summary <- data.frame(
  item = c(
    "Genes in original count matrix",
    "Genes after removing all-zero rows",
    "Genes retained with rowSums(count) >= 10",
    "Samples",
    "Control samples",
    "MPP samples"
  ),
  value = c(
    raw_gene_number,
    nonzero_gene_number,
    filtered_gene_number,
    ncol(mrna_count),
    sum(sample_information$group == "Control"),
    sum(sample_information$group == "MPP")
  ),
  stringsAsFactors = FALSE
)

write.csv(
  count_filter_summary,
  file = "03_count_filtering_summary.csv",
  row.names = FALSE
)

message(
  "低表达过滤后保留基因数：",
  filtered_gene_number
)


## ============================================================================
## 5. DESeq2标准化和VST转换
## ============================================================================

dds <- DESeqDataSetFromMatrix(
  countData = filtered_count,
  colData = sample_information,
  design = ~ group
)

dds <- estimateSizeFactors(
  dds
)

size_factor_table <- data.frame(
  sample = colnames(dds),
  group = as.character(
    colData(dds)$group
  ),
  DESeq2_size_factor = sizeFactors(dds),
  stringsAsFactors = FALSE
)

write.csv(
  size_factor_table,
  file = "04_DESeq2_size_factors.csv",
  row.names = FALSE
)

## blind=TRUE，不利用疾病分组信息
vsd <- varianceStabilizingTransformation(
  dds,
  blind = TRUE
)

vst_matrix <- assay(
  vsd
)

write.csv(
  vst_matrix,
  file = "05_mRNA_VST_expression_matrix.csv",
  row.names = TRUE
)


## ============================================================================
## 6. 样本间Pearson相关性
## ============================================================================

sample_correlation <- cor(
  vst_matrix,
  method = "pearson",
  use = "pairwise.complete.obs"
)

write.csv(
  sample_correlation,
  file = "06_sample_Pearson_correlation_matrix.csv",
  row.names = TRUE
)

## 去掉自身相关系数1后，统计每个样本与其他样本的相关性
correlation_without_diagonal <-
  sample_correlation

diag(
  correlation_without_diagonal
) <- NA_real_

sample_correlation_summary <- data.frame(
  sample = colnames(
    correlation_without_diagonal
  ),
  group = as.character(
    sample_information[
      colnames(correlation_without_diagonal),
      "group"
    ]
  ),
  mean_correlation_with_other_samples =
    colMeans(
      correlation_without_diagonal,
      na.rm = TRUE
    ),
  median_correlation_with_other_samples =
    apply(
      correlation_without_diagonal,
      2,
      median,
      na.rm = TRUE
    ),
  minimum_correlation_with_other_samples =
    apply(
      correlation_without_diagonal,
      2,
      min,
      na.rm = TRUE
    ),
  maximum_correlation_with_other_samples =
    apply(
      correlation_without_diagonal,
      2,
      max,
      na.rm = TRUE
    ),
  stringsAsFactors = FALSE
)

## 使用中位相关系数的箱线图下界作为探索性提示标准
correlation_q1 <- unname(
  quantile(
    sample_correlation_summary$
      median_correlation_with_other_samples,
    probs = 0.25,
    na.rm = TRUE
  )
)

correlation_iqr <- IQR(
  sample_correlation_summary$
    median_correlation_with_other_samples,
  na.rm = TRUE
)

low_correlation_cutoff <- (
  correlation_q1 -
    1.5 * correlation_iqr
)

sample_correlation_summary <-
  sample_correlation_summary %>%
  mutate(
    exploratory_low_correlation_flag =
      ifelse(
        median_correlation_with_other_samples <
          low_correlation_cutoff,
        "Potential low-correlation sample",
        "No"
      ),
    exploratory_cutoff =
      low_correlation_cutoff
  )

write.csv(
  sample_correlation_summary,
  file = "07_sample_correlation_summary.csv",
  row.names = FALSE
)

message(
  "\n探索性低相关样本筛查阈值：",
  round(
    low_correlation_cutoff,
    4
  )
)

print(
  sample_correlation_summary %>%
    select(
      sample,
      group,
      mean_correlation_with_other_samples,
      median_correlation_with_other_samples,
      minimum_correlation_with_other_samples,
      exploratory_low_correlation_flag
    )
)


## ============================================================================
## 7. 样本相关性热图
## ============================================================================

annotation_data <- data.frame(
  Group = sample_information[
    colnames(sample_correlation),
    "group"
  ]
)

rownames(annotation_data) <-
  colnames(sample_correlation)

annotation_colors <- list(
  Group = c(
    "Control" = "#4DBBD5",
    "MPP" = "#E64B35"
  )
)

## 使用1-Pearson correlation作为聚类距离
correlation_distance <- as.dist(
  1 - sample_correlation
)

sample_hclust <- hclust(
  correlation_distance,
  method = "average"
)

## PDF
pdf(
  file = "08_sample_correlation_heatmap.pdf",
  width = 9,
  height = 8
)

pheatmap(
  sample_correlation,
  cluster_rows = sample_hclust,
  cluster_cols = sample_hclust,
  clustering_method = "average",
  annotation_row = annotation_data,
  annotation_col = annotation_data,
  annotation_colors = annotation_colors,
  border_color = NA,
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "black",
  fontsize = 11,
  fontsize_number = 7,
  main = "Sample-to-sample Pearson correlation of VST-transformed mRNA expression"
)

dev.off()

## PNG
png(
  filename = "08_sample_correlation_heatmap.png",
  width = 2700,
  height = 2400,
  res = 300
)

pheatmap(
  sample_correlation,
  cluster_rows = sample_hclust,
  cluster_cols = sample_hclust,
  clustering_method = "average",
  annotation_row = annotation_data,
  annotation_col = annotation_data,
  annotation_colors = annotation_colors,
  border_color = NA,
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "black",
  fontsize = 11,
  fontsize_number = 7,
  main = "Sample-to-sample Pearson correlation of VST-transformed mRNA expression"
)

dev.off()


## ============================================================================
## 8. 独立层次聚类树
## ============================================================================

dendrogram_labels <- paste0(
  sample_names,
  " (",
  sample_information[
    sample_names,
    "group"
  ],
  ")"
)

sample_hclust_with_labels <- sample_hclust

sample_hclust_with_labels$labels <-
  dendrogram_labels[
    match(
      sample_hclust$labels,
      sample_names
    )
  ]

pdf(
  file = "09_sample_hierarchical_clustering.pdf",
  width = 10,
  height = 7
)

par(
  mar = c(
    10,
    4,
    4,
    2
  )
)

plot(
  sample_hclust_with_labels,
  main = "Hierarchical clustering of samples",
  sub = "Distance = 1 - Pearson correlation; linkage = average",
  xlab = "",
  ylab = "Correlation distance",
  hang = -1,
  cex = 0.85
)

abline(
  h = median(
    sample_hclust$height
  ),
  lty = 3
)

dev.off()

png(
  filename = "09_sample_hierarchical_clustering.png",
  width = 3000,
  height = 2100,
  res = 300
)

par(
  mar = c(
    10,
    4,
    4,
    2
  )
)

plot(
  sample_hclust_with_labels,
  main = "Hierarchical clustering of samples",
  sub = "Distance = 1 - Pearson correlation; linkage = average",
  xlab = "",
  ylab = "Correlation distance",
  hang = -1,
  cex = 0.85
)

abline(
  h = median(
    sample_hclust$height
  ),
  lty = 3
)

dev.off()


## ============================================================================
## 9. 文库计数可视化
## ============================================================================

library_size_plot_data <- sample_qc_metrics %>%
  select(
    sample,
    group,
    total_assigned_counts,
    filtered_total_counts
  ) %>%
  pivot_longer(
    cols = c(
      total_assigned_counts,
      filtered_total_counts
    ),
    names_to = "count_type",
    values_to = "count"
  ) %>%
  mutate(
    count_type = recode(
      count_type,
      total_assigned_counts =
        "Total assigned counts",
      filtered_total_counts =
        "Counts after gene filtering"
    ),
    sample = factor(
      sample,
      levels = sample_names
    )
  )

p_library_size <- ggplot(
  library_size_plot_data,
  aes(
    x = sample,
    y = count / 1000000,
    fill = count_type
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.8
    ),
    width = 0.72
  ) +
  labs(
    title = "Count-based library size across samples",
    x = NULL,
    y = "Assigned counts (millions)",
    fill = NULL
  ) +
  theme_bw(
    base_size = 12
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = "10_count_based_library_size.pdf",
  plot = p_library_size,
  width = 10,
  height = 6
)

ggsave(
  filename = "10_count_based_library_size.png",
  plot = p_library_size,
  width = 10,
  height = 6,
  dpi = 300
)


## ============================================================================
## 10. 检测基因数可视化
## ============================================================================

detected_gene_plot_data <- sample_qc_metrics %>%
  select(
    sample,
    group,
    detected_genes_count_gt0,
    detected_genes_count_ge5,
    detected_genes_count_ge10
  ) %>%
  pivot_longer(
    cols = starts_with(
      "detected_genes"
    ),
    names_to = "detection_threshold",
    values_to = "detected_gene_number"
  ) %>%
  mutate(
    detection_threshold = recode(
      detection_threshold,
      detected_genes_count_gt0 =
        "Count > 0",
      detected_genes_count_ge5 =
        "Count >= 5",
      detected_genes_count_ge10 =
        "Count >= 10"
    ),
    detection_threshold = factor(
      detection_threshold,
      levels = c(
        "Count > 0",
        "Count >= 5",
        "Count >= 10"
      )
    ),
    sample = factor(
      sample,
      levels = sample_names
    )
  )

p_detected_gene <- ggplot(
  detected_gene_plot_data,
  aes(
    x = sample,
    y = detected_gene_number,
    fill = detection_threshold
  )
) +
  geom_col(
    position = position_dodge(
      width = 0.82
    ),
    width = 0.75
  ) +
  labs(
    title = "Number of detected mRNA genes across samples",
    x = NULL,
    y = "Number of detected genes",
    fill = "Detection threshold"
  ) +
  theme_bw(
    base_size = 12
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  )

ggsave(
  filename = "11_detected_gene_number.pdf",
  plot = p_detected_gene,
  width = 10,
  height = 6
)

ggsave(
  filename = "11_detected_gene_number.png",
  plot = p_detected_gene,
  width = 10,
  height = 6,
  dpi = 300
)


## ============================================================================
## 11. 合并样本QC汇总表
## ============================================================================

sample_qc_summary <- sample_qc_metrics %>%
  left_join(
    size_factor_table %>%
      select(
        sample,
        DESeq2_size_factor
      ),
    by = "sample"
  ) %>%
  left_join(
    sample_correlation_summary %>%
      select(
        sample,
        mean_correlation_with_other_samples,
        median_correlation_with_other_samples,
        minimum_correlation_with_other_samples,
        exploratory_low_correlation_flag
      ),
    by = "sample"
  )

write.csv(
  sample_qc_summary,
  file = "12_sample_QC_summary.csv",
  row.names = FALSE
)

message("\n样本QC汇总：")

print(
  sample_qc_summary
)


## ============================================================================
## 12. 保存分析对象和软件环境
## ============================================================================

saveRDS(
  list(
    sample_information =
      sample_information,
    sample_QC_metrics =
      sample_qc_metrics,
    count_filter_summary =
      count_filter_summary,
    dds = dds,
    vsd = vsd,
    VST_matrix =
      vst_matrix,
    sample_correlation =
      sample_correlation,
    sample_correlation_summary =
      sample_correlation_summary,
    sample_hierarchical_clustering =
      sample_hclust,
    sample_QC_summary =
      sample_qc_summary
  ),
  file = "13_sample_QC_results.rds"
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  con = "99_sessionInfo.txt"
)


## ============================================================================
## 13. 完成提示
## ============================================================================

message(
  "\n============================================================"
)

message(
  "样本相关性、层次聚类及count-based QC分析完成。"
)

message(
  "主要汇总表：12_sample_QC_summary.csv"
)

message(
  "相关性热图：08_sample_correlation_heatmap.png"
)

message(
  "层次聚类：09_sample_hierarchical_clustering.png"
)

message(
  "文库计数图：10_count_based_library_size.png"
)

message(
  "检测基因数图：11_detected_gene_number.png"
)

message(
  "============================================================"
)