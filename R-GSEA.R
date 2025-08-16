############################################################
## 1. 环境准备与库加载
############################################################
# 设置工作目录
setwd("D://2024-1/2")

# 加载所需R包（按功能分组）
## 差异分析核心包
library(DESeq2)          
## 数据处理包
library(dplyr)           # 数据整理与转换
library(tibble)          # 数据框操作（deframe函数）
library(tidyverse)       # 数据处理集成包
library(data.table)      # 高效数据处理
## 可视化包
library(ggplot2)         # 基础绘图
library(ggrepel)         # 标签避免重叠
library(gridExtra)       # 多图组合
library(enrichplot)      # 富集分析可视化
## 功能富集分析包
library(clusterProfiler) # 富集分析核心包
library(ReactomePA)      # Reactome通路分析（备用）
library(GseaVis)         #增强型GSEA可视化工具
## 小鼠基因注释数据库
library(org.Mm.eg.db)    # 小鼠基因ID转换与注释
library(AnnotationDbi)   # 注释数据库操作工具

############################################################
## 2. 读入count矩阵并过滤低表达基因
############################################################
# 读取原始count矩阵（行名为基因，列名为样本）
rawCountData <- read.csv("mat_mac_lung.csv", header = TRUE, row.names = 1)

# 移除特定样本（"IM.LPS.1"）
rawCountData <- rawCountData[, !colnames(rawCountData) %in% c("IM.LPS.1")]

# 低表达基因过滤参数
minCountsPerSample <- 5                  # 单个样本中基因的最小计数阈值
minProportionSamples <- 0.50 * ncol(rawCountData)  # 需满足最小计数的样本比例

# 计算每个基因在多少样本中满足最小计数，并过滤
genePassFilter <- rowSums(rawCountData > minCountsPerSample) >= minProportionSamples
filteredCountData <- rawCountData[genePassFilter, ]

# 输出过滤前后的基因数量
cat("原始基因数：", nrow(rawCountData), "\n")
cat("过滤后的基因数：", nrow(filteredCountData), "\n")

############################################################
## 3. 构建样本信息数据框（colData）
############################################################
# 提取样本分组信息（从样本名解析：格式如"IM.Ctrl.1" -> 分组为"IM.Ctrl"，处理为"Ctrl"）
sampleInfo <- data.frame(
  sample = colnames(filteredCountData),
  group = factor(sub("(.*)\\.(.*)\\..*", "\\1.\\2", colnames(filteredCountData))),  # 如"IM.Ctrl"
  condition = factor(sub(".*\\.(Ctrl|LPS|CB)\\..*", "\\1", colnames(filteredCountData))),  # 如"Ctrl"
  stringsAsFactors = FALSE
)
# 构建组合分组（group + condition）
sampleInfo$groupCondition <- factor(paste0(sampleInfo$group, ".", sampleInfo$condition))

############################################################
## 4. DESeq2差异表达分析
############################################################
# 构建DESeq2数据集
deseqDataSet <- DESeqDataSetFromMatrix(
  countData = filteredCountData,
  colData   = sampleInfo,
  design    = ~ groupCondition  # 以组合分组作为设计变量
)

# 执行差异表达分析（标准化、差异检验等）
deseqDataSet <- DESeq(deseqDataSet)

############################################################
## 5. 进行rlog归一化（适用于下游可视化）
############################################################
rlogTransformed <- rlog(deseqDataSet, blind = FALSE)

############################################################
## 6. 提取各组间差异分析结果
############################################################
# IM组：LPS vs Ctrl
diffRes_IM_LPS_vs_Ctrl <- results(deseqDataSet, 
                                  contrast = c("groupCondition", "IM.LPS.LPS", "IM.Ctrl.Ctrl"))
# IM组：CB vs LPS
diffRes_IM_CB_vs_LPS <- results(deseqDataSet, 
                                contrast = c("groupCondition", "IM.CB.CB", "IM.LPS.LPS"))
# AM组：LPS vs Ctrl
diffRes_AM_LPS_vs_Ctrl <- results(deseqDataSet, 
                                  contrast = c("groupCondition", "AM.LPS.LPS", "AM.Ctrl.Ctrl"))
# AM组：CB vs LPS
diffRes_AM_CB_vs_LPS <- results(deseqDataSet, 
                                contrast = c("groupCondition", "AM.CB.CB", "AM.LPS.LPS"))


############################################################
## 7. 准备GSEA分析的排序基因列表（以IM.LPS vs Ctrl为例）
############################################################
# 从差异结果中提取基因并按log2FoldChange排序
rankedGenes <- diffRes_IM_LPS_vs_Ctrl %>%
  as.data.frame() %>%
  filter(!is.na(log2FoldChange), !is.na(padj)) %>%  # 过滤缺失值
  mutate(gene = rownames(.), score = log2FoldChange) %>%  # 提取基因名和分数（log2FC）
  arrange(desc(score)) %>%  # 按分数降序排序
  select(gene, score) %>%
  deframe()  # 转换为命名向量（基因名为名，score为值）

# 查看前5个排序结果
head(rankedGenes)


############################################################
## 8. 基因ID转换（Symbol -> EntrezID，适用于GSEA）
############################################################
# 转换为数据框格式便于处理
geneScoreDF <- data.frame(
  symbol = names(rankedGenes),  # 基因Symbol
  score = as.numeric(rankedGenes),  # log2FoldChange作为GSEA分数
  stringsAsFactors = FALSE
) %>%
  filter(is.finite(score))  # 过滤无效分数

# 将小鼠基因Symbol转换为EntrezID
geneScoreDF$entrezID <- mapIds(
  x = org.Mm.eg.db,        # 小鼠基因注释数据库
  keys = geneScoreDF$symbol,  # 输入的基因Symbol
  column = "ENTREZID",     # 目标ID类型
  keytype = "SYMBOL",      # 输入ID类型
  multiVals = "first"      # 多匹配时取第一个结果
)

# 过滤转换失败的基因，保持排序
filteredGeneScores <- geneScoreDF %>%
  filter(!is.na(entrezID)) %>%  # 去除ID转换失败的基因
  arrange(desc(score))          # 保持按分数降序

# 构建GSEA要求的命名向量（EntrezID为名称，score为值）
gseaGeneList <- filteredGeneScores$score
names(gseaGeneList) <- filteredGeneScores$entrezID


############################################################
## 9. GO生物学过程（BP）的GSEA分析
############################################################
# 执行GSEA分析（GO-BP）
gseaResultBP <- gseGO(
  geneList = gseaGeneList,
  OrgDb = org.Mm.eg.db,    # 小鼠注释数据库
  ont = "BP",              # 分析生物学过程（Biological Process）
  minGSSize = 100,         # 基因集最小基因数
  maxGSSize = 500,         # 基因集最大基因数
  pvalueCutoff = 0.05,     # 显著性阈值
  verbose = FALSE          # 不输出详细运行信息
)

# 查看前几行富集结果
head(gseaResultBP)


############################################################
## 10. GSEA结果可视化
############################################################
# 基础气泡图（前10个通路）
dotplotGsea(data = gseaResultBP, topn = 10)

# 按NES排序的气泡图
dotplotGsea(data = gseaResultBP, topn = 10, order.by = 'NES')

# 添加线段的气泡图
dotplotGsea(data = gseaResultBP, topn = 10, order.by = 'NES', add.seg = TRUE)

# 自定义线段样式的气泡图
dotplotGsea(data = gseaResultBP, topn = 10, 
            add.seg = TRUE, line.col = 'orange', line.type = 'dashed')


############################################################
## 11. 保存与加载GSEA结果
############################################################
# 保存GSEA结果（便于后续复用）
saveRDS(gseaResultBP, file = "gsea_GO_BP_results.rds")

# 加载已保存的结果（如需重新分析）
gseaResult <- readRDS("gsea_GO_BP_results.rds")
# 验证加载结果
print(gseaResult)


############################################################
## 12. 特定通路的详细分析（以GO:0071222为例）
############################################################
# 绘制通路的全套富集图
gseaNb(object = gseaResult, geneSetID = 'GO:0071222')

# 提取该通路的核心富集基因
targetPathway <- gseaResult@result[gseaResult@result$ID == "GO:0071222", ]
pathwayCoreGenes <- unlist(strsplit(targetPathway$core_enrichment, split = "/"))
# 查看前10个核心基因
head(pathwayCoreGenes, 10)

# 在富集图中标注特定基因（如EntrezID为"17319"的基因）
gseaNb(object = gseaResult,
       geneSetID = 'GO:0071222',
       subPlot = 2,
       addGene = "17319")


# 备选：使用enrichplot包的gseaplot2可视化，但是我的highlight参数不可用
# 同时查看多个相关包的版本
# > sapply(c("enrichplot", "DOSE", "ggplot2"), packageVersion)
# $enrichplot
# [1]  1 28  4
# $DOSE
# [1] 4 2 0
# $ggplot2
# [1] 3 5 2
# gseaplot2(
#   x = gseaResult,
#   geneSetID = 'GO:0071222',
#   color = "red",
#   base_size = 12,
#   subplots = 1:3,
#   highlight = "17319",
#   title = "GO:0071222 富集图"
# )

# ############################################################
# ## 13. 手动标注GSEA富集图中的目标基因（17319）
# ############################################################
# 
# # 13-1 绘制基础GSEA富集图（3个子图）并保存为对象
# gseaEnrichPlot <- gseaplot2(
#   x = gseaResult,                  # GSEA分析结果对象
#   geneSetID = "GO:0071222",        # 目标通路ID
#   color = "red",                   # 富集曲线颜色
#   base_size = 12,                  # 基础字体大小
#   subplots = 1:3,                  # 显示3个子图（富集曲线+基因分布+排名）
#   title = "GO:0071222富集图"       # 图表标题
# )
# 
# # 13-2 定位目标基因在排序基因列表中的位置
# targetGene <- "17319"              # 目标基因的EntrezID
# # 使用与GSEA分析一致的基因列表变量（gseaGeneList）
# genePosition <- which(names(gseaGeneList) == targetGene)  
# 
# # 13-3 检查基因是否存在于列表中
# if (length(genePosition) == 0) {
#   stop("目标基因17319不在基因列表中，请检查ID是否正确或是否存在于分析集中！")
# }
# 
# # 13-4 分别给3个子图添加标注
# ## 子图1：富集曲线（添加垂直线和文本标注）
# gseaEnrichPlot[[1]] <- gseaEnrichPlot[[1]] +
#   # 垂直线标记基因位置
#   geom_vline(
#     xintercept = genePosition, 
#     color = "blue", 
#     linetype = "dashed", 
#     linewidth = 0.7
#   ) +
#   # 文本标注（动态调整位置避免超出图范围）
#   annotate(
#     "text",
#     x = genePosition,
#     y = max(gseaEnrichPlot[[1]]$data$runningScore) * 0.9,  # 富集曲线峰值附近
#     label = targetGene,
#     color = "blue",
#     size = 4,
#     hjust = ifelse(
#       genePosition > length(gseaGeneList)/2,  # 右半部分右对齐，左半部分左对齐
#       1.1, 
#       -0.1
#     )
#   )
# 
# ## 子图2：基因分布（添加蓝色三角形标记）
# gseaEnrichPlot[[2]] <- gseaEnrichPlot[[2]] +
#   geom_point(
#     aes(x = genePosition, y = 0),  # y=0对应基因分布基线
#     color = "blue",
#     size = 3,
#     shape = 17  # 三角形标记更醒目
#   )
# 
# ## 子图3：基因排名（添加垂直线标记）
# gseaEnrichPlot[[3]] <- gseaEnrichPlot[[3]] +
#   geom_vline(
#     xintercept = genePosition, 
#     color = "blue", 
#     linetype = "dashed", 
#     linewidth = 0.7
#   )
# 
# # 13-5 显示标注后的完整图形
# print(gseaEnrichPlot)
# 
# # 13-6 保存图形（可选，高清格式）
# ggsave(
#   "GSEA_GO0071222_with_gene17319.png",
#   plot = gseaEnrichPlot,
#   width = 10,
#   height = 12,
#   dpi = 300,
#   bg = "white"  # 确保背景为白色，避免透明背景在部分软件中显示异常
# )