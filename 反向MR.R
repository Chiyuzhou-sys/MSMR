#读取抑郁数据
exposure_data <- read.table("PGC_UKB_depression_genome-wide.txt", 
                         header = TRUE,       # 第一行是列名
                         sep = " ",        # 用1个或多个空格作为分隔符
                         stringsAsFactors = FALSE)
head(outcome_dp)
#读取焦虑数据
exposure_data <- read.table(
  file = "anxiety.meta.full.cc.tbl",  # 替换为你的TBL文件路径（如"~/data/sample.tbl"）
  header = TRUE,           # 第一行是否为表头（是则TRUE，否则FALSE）
  sep = "\t",              # 分隔符为制表符
  stringsAsFactors = FALSE  # 字符串不转换为因子（现代R默认，但建议显式指定）
)
head(outcome_anx)
#读取精神分裂数据
exposure_data <- read.table("PGC3_SCZ_wave3.primary.autosome.public.v3.vcf.tsv",sep="\t",header = T)
head(outcome_SCZ)
#读取双相数据
exposure_data <- read.table("daner_PGC_BIP32b_mds7a_0416a.csv",header=T)
head(outcome_BP)
#读取PTSD的数据（EA）
exposure_data <- read.table("SORTED_PTSD_EA9_ALL_study_specific_PCs1.txt", 
                           header = TRUE,       # 第一行是列名
                           sep = "\t",        # 用1个或多个空格作为分隔符
                           stringsAsFactors = FALSE)
head(outcome_PTSD)
#读取惊恐数据
exposure_data <- read.table("pgc-panic2019.vcf.tsv",sep="\t",header = F)
head(outcome_panic)
#读取进食障碍数据
exposure_data <- read.table("pgcAN2.2019-07.vcf.tsv",sep="\t",header = T)
head(outcome_ED)
#RBD
exposure_data <- read.table("GCST90204200_buildGRCh37.tsv",sep="\t",header = T)
head(out_come_RBD)
#筛选工具变量
correlation<-subset(data,P<5e-08)
correlation<-subset(data,P<1e-05)

write.csv(correlation,file = "exposure_filtered_MS105.csv")
write.csv(correlation,file = "exposure_filtered_MS508.csv")
PSY<-system.file("exposure_filtered_MS105.csv",package = "TwoSampleMR")  
head(correlation)

# 部分数据（不含beta值）OR值转化为Beta值（log(OR)）
merged <- merged %>%
  mutate(
    BETA = log(OR),  # 核心转化：Beta = 自然对数(OR)
    SE_BETA = SE / OR  # 同步转化OR的标准误为Beta的标准误
  )
#标准化暴露数据（需对应更改）
data<-data %>%
  select(-X,-V1,-V2,-V6,-V7,-SS,-NC)
names(data) <- c( "SNP_ID","other_allele", "effect_allele",  "Filter_Status",
                  "Effect_Size", "Standard_Error", "Log_P_Value",
                  "Allele_Frequency", "ID","P")
#在线clump
PSY_exp_dat<-read_exposure_data(filename = PSY,sep = ",",snp_col = "SNP_ID",beta_col = "Effect_Size",
                               se_col = "Standard_Error",effect_allele_col = "effect_allele",
                               other_allele_col = "other_allele",pval_col="P")
PSY_exp_dat_clumped<-clump_data(MS_exp_dat,clump_kb = 10000,clump_r2 = 0.001,clump_p1 = 1,clump_p2 = 1,pop="EUR")
#读取MS数据
outcome_MS <- read.csv("broken_MS_data.csv",header = T)
head(outcome_MS)
#后续步骤：merge
merged<-merge(PSY_exp_dat_clumped,outcome_MS,by.x="SNP",by.y="ID")
write.csv(merged,"outcome_PSY_MS105.csv")
#harmony(修改head以便运行)
outcome_dat<-read_outcome_data(snps=PSY_exp_dat_clumped$SNP,
                               filename="outcome_PSY_MS105.csv",sep = ",",snp_col = "SNP",
                               beta_col = "beta",
                               se_col = "se",
                               effect_allele_col = "A1",
                               other_allele_col = "A2",
                               eaf_col = "eaf",
                               pval_col="p")
dat<-harmonise_data(exposure_dat = PSY_exp_dat_clumped,outcome_dat=outcome_dat)
write.csv(dat,"harmonised_MS_ADP_data105.csv")
mr(dat)