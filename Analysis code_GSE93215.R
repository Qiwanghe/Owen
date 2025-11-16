rm(list = ls())
library(GEOquery)
library(tidyverse)
library(limma)
library(sva)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(dplyr)
library(stringr)

# GEO数据集下载 ---------------------------------------------------------------

# 下载数据集，不下载注释文件和平台文件
gse_GSE93215 <- getGEO('GSE93215', # 数据集
                        destdir = 'download', # 路径
                        AnnotGPL = F, # 不下载注释文件
                        getGPL = F) # 不下载平台文件

# 表达矩阵和分组文件 ---------------------------------------------------------------

# 提取表达矩阵
mat_GSE93215_expr <- exprs(gse_GSE93215[[1]])
# 提取样本信息
dat_GSE93215_pheno <- pData(gse_GSE93215[[1]])

# 对样本进行分组
colnames(dat_GSE93215_pheno)
dat_GSE93215_group <- dat_GSE93215_pheno[, c('geo_accession', 'title', 'source_name_ch1')]

# 根据关键词将样本分组，要具体情况具体分析
colnames(dat_GSE93215_group) <- c('sample', 'title', 'group')
table(dat_GSE93215_group$group)

# 使用 grepl() 进行部分字符串匹配
dat_GSE93215_group <- dat_GSE93215_group %>%
  mutate(
    group_new = case_when(
      # 如果 group 列包含 "Acutely injured subject"
      grepl("Acutely injured subject", group) ~ "Fracture healing",
      # 如果 group 列包含 "Healthy volunteer"
      grepl("Healthy volunteer", group) ~ "Control",
      # 其他情况（理论上不应该有）
      TRUE ~ "Unknown"
    )
  ) %>%
  # 选择需要的列
  select(sample, group = group_new)

# 查看分组结果
table(dat_GSE93215_group$group)

# 探针合并 ---------------------------------------------------------------

# 获取平台文件，不下载注释文件
unique(dat_GSE93215_pheno$platform_id)
gpl_GSE93215 <- getGEO(unique(dat_GSE93215_pheno$platform_id),
                       destdir = 'download',
                       AnnotGPL = F)

colnames(dat_GSE93215_gpl)

# 去掉一个探针对应多个基因的和空值
dat_GSE93215_gpl <- dat_GSE93215_gpl[, c('ID', 'Gene Symbol')] %>%
  dplyr::filter(!grepl('///', `Gene Symbol`) & `Gene Symbol` != '')
# 对基因名去重
dat_GSE93215_gpl <- dat_GSE93215_gpl[!duplicated(dat_GSE93215_gpl$`Gene Symbol`), ]
rownames(dat_GSE93215_gpl) <- dat_GSE93215_gpl$ID
gene_id_GSE93215 <- intersect(rownames(mat_GSE93215_expr), rownames(dat_GSE93215_gpl))
dat_GSE93215_expr <- mat_GSE93215_expr[gene_id_GSE93215, dat_GSE93215_group$sample] %>% as.data.frame()
dat_GSE93215_gpl <- dat_GSE93215_gpl[gene_id_GSE93215, ]
rownames(dat_GSE93215_expr) <- dat_GSE93215_gpl$`Gene Symbol`

# 整理样本顺序
dat_GSE93215_group <- dat_GSE93215_group %>% 
  dplyr::arrange((group))
dat_GSE93215_expr <- dat_GSE93215_expr[, dat_GSE93215_group$sample]

# 数据处理 ---------------------------------------------------------------

# 表达矩阵的数值范围
range(dat_GSE93215_expr)

# 负值处理
# 如果最小值是负的，处理方法为：整个表达谱加上最小值的绝对值
if (min(dat_GSE93215_expr) < 0) {
  dat_GSE93215_expr <- dat_GSE93215_expr + abs(min(dat_GSE93215_expr))
} else{
  print('没有负值')
}
range(dat_GSE93215_expr)

# 对数化处理
# 找找表达谱的最小值、下四分位值、中位值、上四分位值、99值和最大值
quant_GSE93215 <- quantile(dat_GSE93215_expr, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = T)
quant_GSE93215
# 只要以下情况出现之一就需要对数据进行对数化处理
# 99值很大
# 最大最小值之差很大
# 上下四分位值都很小
if ((quant_GSE93215[5] > 100) |
    (quant_GSE93215[6] - quant_GSE93215[1] > 50) |
    (quant_GSE93215[2] < 1 & quant_GSE93215[4] > 1 & quant_GSE93215[4] < 2)) {
  dat_GSE93215_expr <- log2(dat_GSE93215_expr + 1)
} else{
  print('不用对数化')
}
range(dat_GSE93215_expr)

# 数据保存 ---------------------------------------------------------------
saveRDS(dat_GSE93215_expr, file = 'output/dat_GSE93215_expr.Rds')
saveRDS(dat_GSE93215_group, file = 'output/dat_GSE93215_group.Rds')

rm(list = ls())
dat_expr <- readRDS('output/dat_GSE93215_expr.Rds')
dat_group <- readRDS('output/dat_GSE93215_group.Rds')

# 差异分析 ---------------------------------------------------------------

# 创建模型矩阵
design <- model.matrix( ~ 0 + factor(dat_group$group))
colnames(design) <- levels(factor(dat_group$group))
rownames(design) <- dat_group$sample

# 使用线性模型拟合表达数据
fit <- lmFit(dat_expr, design)

# 为组间差异创建对照
contrasts <- c('Fracture healing-Control')
# 一定要疾病组在前，对照组在后

# 创建线性对比矩阵
cont_matrix <- makeContrasts(contrasts = contrasts, levels = design)

# 对拟合的线性模型进行再次拟合
fit2 <- contrasts.fit(fit, cont_matrix)

# Bayes调整
fit2 <- eBayes(fit2)

# 提取差异分析结果
dat_res_diff <- topTable(fit2, coef = contrasts, n = Inf) %>% na.omit()

# 将为0的p值改成除0外最小的p值，以防止p值为0取不到对数
dat_res_diff$P.Value[dat_res_diff$P.Value == 0] <- min(dat_res_diff$P.Value[dat_res_diff$P.Value != 0])
dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val == 0] <- min(dat_res_diff$adj.P.Val[dat_res_diff$adj.P.Val != 0])

# 筛选差异基因的阈值
logFC_cutoff <- 0
dat_res_diff$change <- ifelse(
  dplyr::between(dat_res_diff$logFC, -logFC_cutoff, logFC_cutoff) |
    dat_res_diff$P.Val >= 0.05,
  'Not',
  ifelse(dat_res_diff$logFC >= logFC_cutoff, 'Up', 'Down')
)
table(dat_res_diff$change)

# 差异基因
gene_DEGs <- dat_res_diff %>%
  dplyr::filter(change != 'Not') %>%
  dplyr::arrange(desc(logFC)) %>%
  rownames()

saveRDS(gene_DEGs, file = 'output/gene_DEGs.Rds')
