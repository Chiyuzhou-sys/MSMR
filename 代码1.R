#加载包
library(TwoSampleMR)
library(tidyverse)
library(dplyr)

#读取MS数据并拆分
data <- read.table("ieu-b-18.vcf",header=F)
head(data)
data <- data %>%
  separate(V10, into = c("ES", "SE", "LP", "ID"),sep = ":", remove = TRUE)
data$LP <- as.numeric(data$LP)
data$P <- 10^(-data$LP)
write.csv(data,"broken_MS_data.csv")

#读取拆分好的数据作为暴露
data <- read.csv("broken_MS_data.csv",header = T)

#筛选工具变量
correlation<-subset(data,P<5e-08)
correlation<-subset(data,P<1e-05)

write.csv(correlation,file = "exposure_filtered_MS105.csv")
MS<-system.file("exposure_filtered_MS105.csv",package = "TwoSampleMR")  
head(correlation)
#在线clump
MS_exp_dat<-read_exposure_data(filename = MS,sep = ",",snp_col = "ID",beta_col = "ES",
                               se_col = "SE",effect_allele_col = "V5",
                               other_allele_col = "V4",pval_col="P")
MS_exp_dat_clumped<-clump_data(MS_exp_dat,clump_kb = 10000,clump_r2 = 0.001,clump_p1 = 1,clump_p2 = 1,pop="EUR")
#读取抑郁数据
outcome_dp <- read.table("PGC_UKB_depression_genome-wide.txt", 
                   header = TRUE,       # 第一行是列名
                   sep = " ",        # 用1个或多个空格作为分隔符
                   stringsAsFactors = FALSE)
head(outcome_dp)
#读取焦虑数据
outcome_anx <- read.table(
  file = "anxiety.meta.full.cc.tbl",  # 替换为你的TBL文件路径（如"~/data/sample.tbl"）
  header = TRUE,           # 第一行是否为表头（是则TRUE，否则FALSE）
  sep = "\t",              # 分隔符为制表符
  stringsAsFactors = FALSE  # 字符串不转换为因子（现代R默认，但建议显式指定）
)
head(outcome_anx)
#读取精神分裂数据
outcome_SCZ <- read.table("PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv",sep="\t",header = T)
head(outcome_SCZ)
#读取双相数据
outcome_BP <- read.table("daner_PGC_BIP32b_mds7a_0416a.csv",header=T)
head(outcome_BP)
#读取PTSD的数据（EA）
outcome_PTSD <- read.table("SORTED_PTSD_EA9_ALL_study_specific_PCs1.txt", 
                         header = TRUE,       # 第一行是列名
                         sep = "\t",        # 用1个或多个空格作为分隔符
                         stringsAsFactors = FALSE)
head(outcome_PTSD)
#读取惊恐数据
outcome_panic <- read.table("pgc-panic2019.vcf.tsv",sep="\t",header = F)
head(outcome_panic)
#读取进食障碍数据
outcome_ED <- read.table("pgcAN2.2019-07.vcf.tsv",sep="\t",header = T)
head(outcome_ED)
#RBD
outcome_RBD <- read.table("GCST90204200_buildGRCh37.tsv",sep="\t",header = T)
head(out_come_RBD)

#后续步骤：merge
merged<-merge(MS_exp_dat_clumped,outcome_dp,by.x="SNP",by.y="MarkerName")
write.csv(merged,"outcome_MS_dp105.csv")

# 部分数据（不含beta值）OR值转化为Beta值（log(OR)）
merged <- merged %>%
  mutate(
    BETA = log(OR),  # 核心转化：Beta = 自然对数(OR)
    SE_BETA = SE / OR  # 同步转化OR的标准误为Beta的标准误
  )
#harmony
outcome_dat<-read_outcome_data(snps=MS_exp_dat_clumped$SNP,
                               filename="outcome_MS_DP105.csv",sep = ",",snp_col = "SNP",
                               beta_col = "beta",
                               se_col = "se",
                               effect_allele_col = "A1",
                               other_allele_col = "A2",
                               eaf_col = "eaf",
                               pval_col="p")
dat<-harmonise_data(exposure_dat = MS_exp_dat_clumped,outcome_dat=outcome_dat)
write.csv(dat,"harmonised_MS_ADP_data105.csv")
#MR后续步骤（见另附文件）
mr(dat)
mr_heterogeneity(dat)
mr_pleiotropy_test(dat)