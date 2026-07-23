rm(list = ls())
gc()

options(stringsAsFactors = FALSE)
options(scipen = 999)
set.seed(20260717)


## ============================================================================
## 0. 路径设置
## ============================================================================

project_path <- "/data/nas1/sundangge/repair/NN-0129-3"
output_dir <- file.path(project_path, "PCA")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
setwd(output_dir)

message("输出目录：", normalizePath(output_dir, mustWork = TRUE))

select = dplyr::select
filter = dplyr::filter
summarise = dplyr::summarise

mrna.count <- read.csv("../01_data/01_NN/lncRNA/mRNA_count.csv", row.names = 1)

## ============================================================================
## 1. 加载R包
## ============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

options(bitmapType = "cairo")


## ============================================================================
## 2. 整理mRNA count矩阵
## ============================================================================

## 确保表达矩阵为数值型
mrna.count <- as.matrix(mrna.count)

suppressWarnings(
  storage.mode(mrna.count) <- "numeric"
)

if (anyNA(mrna.count)) {
  stop(
    "mRNA count矩阵中存在NA或无法转换为数值的内容，",
    "请检查mRNA_count.csv。"
  )
}

if (any(mrna.count < 0)) {
  stop("mRNA count矩阵中存在负数。")
}

## DESeq2要求count为整数
non_integer <- abs(
  mrna.count - round(mrna.count)
) > 1e-8

if (any(non_integer)) {
  warning(
    "mRNA count矩阵中存在非整数，已进行四舍五入；",
    "请确认输入文件为原始count矩阵。"
  )
  
  mrna.count <- round(mrna.count)
}

## 检查重复基因名
if (anyDuplicated(rownames(mrna.count))) {
  
  message(
    "检测到重复基因ID，按基因ID合并count。"
  )
  
  mrna.count <- rowsum(
    mrna.count,
    group = rownames(mrna.count),
    reorder = FALSE
  )
}

## 删除所有样本中均未表达的基因
mrna.count <- mrna.count[
  rowSums(mrna.count) > 0,
  ,
  drop = FALSE
]

message(
  "mRNA count矩阵维度：",
  nrow(mrna.count),
  " genes × ",
  ncol(mrna.count),
  " samples"
)


## ============================================================================
## 3. 构建样本分组
## ============================================================================

sample_name <- colnames(mrna.count)

sample_group <- case_when(
  
  grepl(
    "^NN9N",
    sample_name,
    ignore.case = TRUE
  ) ~ "Control",
  
  grepl(
    "^NN9C",
    sample_name,
    ignore.case = TRUE
  ) ~ "MPP",
  
  TRUE ~ NA_character_
)

sample_information <- data.frame(
  sample = sample_name,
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
  levels = c("Control", "MPP")
)

rownames(sample_information) <-
  sample_information$sample

message("\n样本分组：")
print(
  table(sample_information$group)
)

write.csv(
  sample_information,
  file = "01_mRNA_PCA_sample_information.csv",
  row.names = FALSE
)


## ============================================================================
## 4. 构建DESeq2对象并进行VST转换
## ============================================================================

dds <- DESeqDataSetFromMatrix(
  countData = mrna.count,
  colData = sample_information,
  design = ~ group
)

## 过滤极低表达基因
## 至少总count达到10
keep_gene <- rowSums(
  counts(dds)
) >= 10

dds <- dds[
  keep_gene,
]

message(
  "PCA低表达过滤后保留基因数：",
  nrow(dds)
)

## blind=TRUE用于无监督样本QC，
## 转换时不利用MPP/Control分组信息
vsd <- vst(
  dds,
  blind = TRUE
)

vst_matrix <- assay(vsd)

write.csv(
  vst_matrix,
  file = "02_mRNA_VST_expression_matrix.csv",
  row.names = TRUE
)


## ============================================================================
## 5. 选择高变基因并进行PCA
## ============================================================================

## 与DESeq2 plotPCA的常用逻辑一致：
## 使用方差最高的前500个基因
gene_variance <- apply(
  vst_matrix,
  1,
  var
)

gene_variance <- sort(
  gene_variance,
  decreasing = TRUE
)

ntop <- min(
  500,
  length(gene_variance)
)

top_variable_genes <- names(
  gene_variance
)[seq_len(ntop)]

write.csv(
  data.frame(
    gene = names(gene_variance),
    VST_variance = as.numeric(gene_variance),
    selected_for_PCA =
      names(gene_variance) %in%
      top_variable_genes,
    stringsAsFactors = FALSE
  ),
  file = "03_mRNA_gene_variance_for_PCA.csv",
  row.names = FALSE
)

pca_result <- prcomp(
  t(
    vst_matrix[
      top_variable_genes,
      ,
      drop = FALSE
    ]
  ),
  center = TRUE,
  scale. = FALSE
)

explained_variance <- (
  pca_result$sdev^2 /
    sum(pca_result$sdev^2)
) * 100

explained_variance_table <- data.frame(
  PC = paste0(
    "PC",
    seq_along(explained_variance)
  ),
  explained_variance_percent =
    explained_variance,
  cumulative_variance_percent =
    cumsum(explained_variance),
  stringsAsFactors = FALSE
)

write.csv(
  explained_variance_table,
  file = "04_mRNA_PCA_explained_variance.csv",
  row.names = FALSE
)


## ============================================================================
## 6. 整理PCA坐标
## ============================================================================

pca_coordinates <- as.data.frame(
  pca_result$x
)

pca_coordinates$sample <-
  rownames(pca_coordinates)

pca_coordinates <- pca_coordinates %>%
  left_join(
    sample_information %>%
      select(sample, group),
    by = "sample"
  )

if (anyNA(pca_coordinates$group)) {
  stop("PCA坐标与样本分组匹配失败。")
}

write.csv(
  pca_coordinates,
  file = "05_mRNA_PCA_coordinates.csv",
  row.names = FALSE
)

message(
  "\nPC1解释率：",
  round(explained_variance[1], 2),
  "%"
)

message(
  "PC2解释率：",
  round(explained_variance[2], 2),
  "%"
)


## ============================================================================
## 7. 基于组内PC1和PC2进行初步离群样本筛查
## ============================================================================

## 注意：
## 该分析仅用于识别需要进一步检查的可疑样本，
## 不应仅凭PCA距离自动删除样本。
##
## 在每个疾病组内部计算PC1和PC2的Mahalanobis距离，
## 使用卡方分布P < 0.01作为初步异常提示阈值。

calculate_group_mahalanobis <- function(current_data) {
  
  pc_matrix <- as.matrix(
    current_data[
      ,
      c("PC1", "PC2"),
      drop = FALSE
    ]
  )
  
  group_center <- colMeans(
    pc_matrix
  )
  
  group_covariance <- cov(
    pc_matrix
  )
  
  ## 防止小样本情况下协方差矩阵奇异
  if (
    det(group_covariance) <=
    .Machine$double.eps
  ) {
    
    warning(
      "分组 ",
      as.character(current_data$group[1]),
      " 的PC协方差矩阵接近奇异，",
      "Mahalanobis离群检测结果设为不可评价。"
    )
    
    current_data$mahalanobis_distance <-
      NA_real_
    
    current_data$outlier_pvalue <-
      NA_real_
    
    current_data$outlier_flag <-
      "Not evaluable"
    
    return(current_data)
  }
  
  current_data$mahalanobis_distance <-
    mahalanobis(
      x = pc_matrix,
      center = group_center,
      cov = group_covariance
    )
  
  current_data$outlier_pvalue <- pchisq(
    current_data$mahalanobis_distance,
    df = 2,
    lower.tail = FALSE
  )
  
  current_data$outlier_flag <- ifelse(
    current_data$outlier_pvalue < 0.01,
    "Potential outlier",
    "No"
  )
  
  current_data
}

pca_outlier_result <- pca_coordinates %>%
  group_by(group) %>%
  group_modify(
    ~ calculate_group_mahalanobis(.x)
  ) %>%
  ungroup()

write.csv(
  pca_outlier_result,
  file = "06_mRNA_PCA_outlier_screening.csv",
  row.names = FALSE
)

message("\nPCA离群样本初步筛查：")

print(
  pca_outlier_result %>%
    select(
      sample,
      group,
      PC1,
      PC2,
      mahalanobis_distance,
      outlier_pvalue,
      outlier_flag
    )
)


## ============================================================================
## 8. 准备绘图
## ============================================================================

pc1_label <- paste0(
  "PC1 (",
  round(explained_variance[1], 1),
  "%)"
)

pc2_label <- paste0(
  "PC2 (",
  round(explained_variance[2], 1),
  "%)"
)

plot_data <- pca_outlier_result %>%
  mutate(
    outlier_shape = case_when(
      outlier_flag ==
        "Potential outlier" ~ "Potential outlier",
      TRUE ~ "Other samples"
    )
  )


## ============================================================================
## 9. PCA图：不显示样本名
## ============================================================================

p_pca <- ggplot(
  plot_data,
  aes(
    x = PC1,
    y = PC2,
    color = group,
    shape = outlier_shape
  )
) +
  stat_ellipse(
    aes(
      group = group,
      color = group
    ),
    type = "norm",
    level = 0.95,
    linewidth = 0.7,
    linetype = 2,
    show.legend = FALSE
  ) +
  geom_point(
    size = 4,
    alpha = 0.9,
    stroke = 1
  ) +
  scale_color_manual(
    values = c(
      "Control" = "#4DBBD5",
      "MPP" = "#E64B35"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Other samples" = 16,
      "Potential outlier" = 8
    )
  ) +
  labs(
    title = "Principal component analysis of mRNA expression",
    subtitle = paste0(
      "PCA based on the ",
      ntop,
      " most variable genes after VST"
    ),
    x = pc1_label,
    y = pc2_label,
    color = "Group",
    shape = "Outlier screening"
  ) +
  theme_bw(
    base_size = 13
  ) +
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    ),
    plot.subtitle = element_text(
      hjust = 0.5
    ),
    panel.grid.minor = element_blank(),
    legend.position = "right"
  )

ggsave(
  filename = "07_mRNA_PCA.pdf",
  plot = p_pca,
  width = 7.5,
  height = 6
)

ggsave(
  filename = "07_mRNA_PCA.png",
  plot = p_pca,
  width = 7.5,
  height = 6,
  dpi = 300
)


## ============================================================================
## 10. PCA图：显示样本名
## ============================================================================

p_pca_label <- p_pca +
  ggrepel::geom_text_repel(
    aes(label = sample),
    size = 3.5,
    box.padding = 0.4,
    point.padding = 0.3,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  labs(
    title = "Principal component analysis of mRNA expression",
    subtitle = paste0(
      "Sample labels; ",
      ntop,
      " most variable genes after VST"
    )
  )

ggsave(
  filename = "08_mRNA_PCA_with_sample_labels.pdf",
  plot = p_pca_label,
  width = 8.5,
  height = 6.5
)

ggsave(
  filename = "08_mRNA_PCA_with_sample_labels.png",
  plot = p_pca_label,
  width = 8.5,
  height = 6.5,
  dpi = 300
)


## ============================================================================
## 11. 保存PCA对象及运行环境
## ============================================================================

saveRDS(
  list(
    dds = dds,
    vsd = vsd,
    PCA = pca_result,
    PCA_coordinates = pca_coordinates,
    PCA_outlier_screening =
      pca_outlier_result,
    explained_variance =
      explained_variance_table,
    top_variable_genes =
      top_variable_genes
  ),
  file = "09_mRNA_PCA_results.rds"
)

writeLines(
  capture.output(
    sessionInfo()
  ),
  con = "99_sessionInfo.txt"
)

message(
  "\n============================================================"
)

message("mRNA PCA分析完成。")

message(
  "PCA图：07_mRNA_PCA.png"
)

message(
  "带标签PCA图：08_mRNA_PCA_with_sample_labels.png"
)

message(
  "离群样本筛查：06_mRNA_PCA_outlier_screening.csv"
)

message(
  "============================================================"
)