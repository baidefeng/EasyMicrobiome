#!/usr/bin/env Rscript

# 关闭警告信息
options(warn = -1)

# 设置清华源
site <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN"
options(repos = c(CRAN = site))

# 解析命令行参数
if (!suppressWarnings(suppressMessages(require("optparse", character.only = TRUE)))) {
  install.packages("optparse", repos = site)
  require("optparse", character.only = TRUE)
}

option_list <- list(
  make_option(c("-i", "--input"), type = "character",
              default = "result/tax/otutab_amplicon.txt",
              help = "OTU/ASV table [default %default]"),
  make_option(c("-g", "--group"), type = "character",
              default = "result/tax/sample_amplicon.txt",
              help = "Group information [default %default]"),
  make_option(c("-t", "--tax"), type = "character",
              default = "result/tax/taxonomy_amplicon.txt",
              help = "Taxonomy information [default %default]"),
  make_option(c("-o", "--output"), type = "character",
              default = "result/tax/",
              help = "Output directory [default %default]"),
  make_option(c("-w", "--width"), type = "numeric",
              default = 120 * 1.5,
              help = "Figure width (mm) [default %default]"),
  make_option(c("-e", "--height"), type = "numeric",
              default = 80 * 1.5,
              help = "Figure height (mm) [default %default]")
)

opts <- parse_args(OptionParser(option_list = option_list))
if (opts$output == "") opts$output <- opts$input

# ============================================================
# 1. 安装并加载所需 R 包
# ============================================================

cran_packages <- c("BiocManager", "dplyr", "ggplot2", "forcats",
                   "conflicted", "ggstar", "ggrepel", "igraph",
                   "tidyverse", "ggClusterNet")

for (p in cran_packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "ggClusterNet") {
      if (!requireNamespace("remotes", quietly = TRUE)) {
        install.packages("remotes")
      }
      remotes::install_github("taowenmicro/ggClusterNet")
    } else {
      install.packages(p)
    }
  }
  library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
}

bioc_packages <- c("MicrobiotaProcess", "phyloseq", "ggtree", "ggtreeExtra")

for (p in bioc_packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    BiocManager::install(p, update = FALSE, ask = FALSE)
  }
  library(p, character.only = TRUE, quietly = TRUE, warn.conflicts = FALSE)
}

conflict_prefer("filter", "dplyr")
conflict_prefer("select", "dplyr")
conflict_prefer("tax_table", "phyloseq")

# ============================================================
# 2. 导入数据并构建 phyloseq 对象
# ============================================================

OTU <- read.table(opts$input, check.names = FALSE, row.names = 1,
                  header = TRUE, sep = "\t")
sample <- read.table(opts$group, check.names = FALSE, row.names = 1,
                     header = TRUE, sep = "\t")
Tax <- read.table(opts$tax, check.names = FALSE, row.names = 1,
                  header = TRUE, sep = "\t")

ps <- phyloseq(
  sample_data(sample),
  otu_table(as.matrix(OTU), taxa_are_rows = TRUE),
  tax_table(as.matrix(Tax))
)

# ============================================================
# 3. 输出目录
# ============================================================

netpath <- paste0(opts$output, "/network.new/")
dir.create(netpath, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# 4. 计算相关矩阵，并截断负值以避免 igraph 模块度报错
# ============================================================

cor_result <- corMicro(
  ps = ps,
  N = 200,
  r.threshold = 0.6,
  p.threshold = 0.05,
  method = "spearman"
)

cortab <- cor_result[[1]]

# 关键修复：将负相关截断为 0，消除 igraph 模块度计算中的负权重
cortab[cortab < 0] <- 0

saveRDS(cortab, paste0(netpath, "cor.matrix.pos.rds"))

# ============================================================
# 5. 基于正相关矩阵进行模块划分和布局
# ============================================================

layout_result <- model_maptree2(
  cor = cortab,
  method = "cluster_fast_greedy"
)

node   <- layout_result[[1]]
module <- layout_result[[2]]

# 构建 igraph 对象以计算节点属性
ig <- make_igraph(cortab)

# 安全检查：igraph 顶点数
n_ig_v <- length(igraph::V(ig))
n_ig_e <- length(igraph::E(ig))
cat("igraph 顶点数：", n_ig_v, "，边数：", n_ig_e, "\n")

if (n_ig_v == 0) {
  stop("make_igraph(cortab) 返回了空图：cortab 中可能不存在任何有效正相关边，",
       "请检查 corMicro 结果或阈值设置。")
}

# ---- 关键修复：node 的节点 ID 列名是 elements，不是 ID ----
if (!"elements" %in% colnames(node)) {
  # 兼容性兜底：若某些版本返回 ID，则重命名为 elements
  if ("ID" %in% colnames(node)) {
    colnames(node)[colnames(node) == "ID"] <- "elements"
  } else {
    stop("node 中既无 elements 也无 ID 列，实际列名：",
         paste(colnames(node), collapse = ", "))
  }
}

# 按名匹配 degree，避免 NA 索引导致长度塌缩
ig_names   <- igraph::V(ig)$name
ig_degrees <- as.numeric(igraph::degree(ig))
names(ig_degrees) <- ig_names

cat("node 行数:", nrow(node), "\n")
cat("node$elements 前 5 个:",
    paste(head(as.character(node$elements), 5), collapse = ", "), "\n")
cat("igraph 顶点名前 5 个:",
    paste(head(ig_names, 5), collapse = ", "), "\n")
cat("ID 交集数量:",
    length(intersect(as.character(node$elements), ig_names)), "\n")

deg_vec <- ig_degrees[as.character(node$elements)]
if (all(is.na(deg_vec))) {
  # 尝试去除下划线/空格等常见格式差异后再匹配一次
  clean <- function(x) gsub("[_[:space:]]", "", x)
  deg_vec <- ig_degrees[match(clean(as.character(node$elements)), clean(ig_names))]
  if (all(is.na(deg_vec))) {
    warning("node$elements 与 igraph 顶点名完全不匹配，degree 将全部设为 0。",
            "请检查 cortab 的行列名格式是否与 model_maptree2 输出一致。")
  }
}

node$igraph.degree <- as.numeric(deg_vec)
node$igraph.degree[is.na(node$igraph.degree)] <- 0

# 合并分类学信息（Phylum）
tax_df <- as.data.frame(Tax, stringsAsFactors = FALSE)
tax_df$ID <- rownames(tax_df)

if ("Phylum" %in% colnames(tax_df)) {
  phy_col <- "Phylum"
} else {
  phy_col <- colnames(tax_df)[1]
}

phy_df <- tax_df[, c("ID", phy_col), drop = FALSE]
colnames(phy_df) <- c("ID", "Phylum")

# 若 node 中已有同名列，先删掉避免 merge 产生 .x/.y 后缀
if ("Phylum" %in% colnames(node)) node$Phylum <- NULL

# ---- 关键修复：merge 按 elements ↔ ID ----
node <- merge(node, phy_df, by.x = "elements", by.y = "ID", all.x = TRUE)

# ============================================================
# 6. 提取边数据用于可视化（向量化取代双重 for 循环）
# ============================================================

# 6.1 向量化提取上三角非零元素
idx <- which(upper.tri(cortab), arr.ind = TRUE)
idx <- idx[cortab[idx] != 0, , drop = FALSE]

edge <- data.frame(
  X1 = rownames(cortab)[idx[, 1]],
  X2 = colnames(cortab)[idx[, 2]],
  cor = cortab[idx],
  stringsAsFactors = FALSE
)

# 6.2 为边添加坐标（使用 match 替代 merge，速度极快）
# node 的节点 ID 列是 elements，坐标为 X1/X2
node_coords <- data.frame(
  ID = as.character(node$elements),
  x  = node$X1,
  y  = node$X2,
  stringsAsFactors = FALSE
)

edge$X1_x <- node_coords$x[match(edge$X1, node_coords$ID)]
edge$X1_y <- node_coords$y[match(edge$X1, node_coords$ID)]
edge$X2_x <- node_coords$x[match(edge$X2, node_coords$ID)]
edge$X2_y <- node_coords$y[match(edge$X2, node_coords$ID)]

# 剔除坐标缺失的边（防止某些边对应的节点未在 node 表中）
edge <- edge[!is.na(edge$X1_x) & !is.na(edge$X2_x), , drop = FALSE]

# ============================================================
# 7. 绘制网络图
# ============================================================

# 作图前把 X1/X2 重命名为 x/y，保证 aes(x, y) 能取到列
node_plot <- node
colnames(node_plot)[colnames(node_plot) == "X1"] <- "x"
colnames(node_plot)[colnames(node_plot) == "X2"] <- "y"

p <- ggplot() +
  geom_segment(
    aes(x = X1_x, y = X1_y, xend = X2_x, yend = X2_y, color = cor),
    data = edge,
    linewidth = 0.2,
    alpha = 0.7
  ) +
  geom_point(
    aes(x, y, fill = Phylum, size = igraph.degree),
    pch = 21,
    data = node_plot,
    color = "white"
  ) +
  scale_colour_gradient(low = "#66c2a4", high = "#BC80BD") +
  scale_size(range = c(0.6, 3.5)) +
  scale_x_continuous(breaks = NULL) +
  scale_y_continuous(breaks = NULL) +
  theme(
    panel.background = element_rect(fill = "white", colour = NA),
    plot.title       = element_text(hjust = 0.5),
    axis.title.x     = element_blank(),
    axis.title.y     = element_blank(),
    legend.background = element_rect(colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank()
  )

ggsave(paste0(opts$output, "Spearman_network_pos.pdf"),
       plot = p, width = 10, height = 6, dpi = 600)

# 保存节点和边数据，便于后续检查
write.table(node, paste0(netpath, "node_pos.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(edge, paste0(netpath, "edge_pos.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cat("网络分析完成。\n")
cat("相关矩阵（负值已截断）:", paste0(netpath, "cor.matrix.pos.rds"), "\n")
cat("网络图:", paste0(opts$output, "Spearman_network_pos.pdf"), "\n")