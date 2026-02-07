library(TwoSampleMR)
library(psych)      # 用于Steiger检验
library(dplyr)
library(ggplot2)
#Steiger 因果方向检验
exposure_SCZ <- read.table("exposure_filtered_SCZ105.csv",sep="\t",header = T)
exposure_bp <- read.table("exposure_filtered_BP105.csv",sep="\t",header = T)
outcome_MS <- read.csv("broken_MS_data.csv",header = T)
scz_exp <- extract_instruments(
  outcomes = exposure_SCZ$id,
  p1 = 1e-05,
  clump = TRUE,
  r2 = 0.001,      # LD clumping r2阈值
  kb = 10000,      # LD clumping窗口
  access_token = NULL
)
MS_exp_dat <- extract_instruments(outcomes = exposure_SCZ)
head(MS_exp_dat)
SCZ_out_dat <- extract_outcome_data(snps = MS_exp_dat$SNP, outcomes = 'ieu-a-7')
dat <- harmonise_data(bmi_exp_dat, chd_out_dat)
out <- directionality_test(hdat)
out
stout <- directionality_test(hdat)
#Steiger 因果方向检验
head(exposure_SCZ)
head(outcome_MS)
head(exposure_bp)
head(harmonised_data)
harmonised_data <- read.csv("harmonised_SCZ_MS_data105.csv",header = T)
#计算数值
quick_steiger_test <- function() {
  # 参数
  scz_h2 <- 0.3388
  ms_h2 <- 0.1050
  scz_N <- 170114.7
  ms_N <- 112192.6
  
  # 快速计算平均值
  r2_scz <- mean(
    ((2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.exposure^2) /
       (2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.exposure^2 + 
          harmonised_data$se.exposure^2 * scz_N)) / scz_h2,
    na.rm = TRUE
  )
  
  r2_ms <- mean(
    ((2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.outcome^2) /
       (2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.outcome^2 + 
          harmonised_data$se.outcome^2 * ms_N)) / ms_h2,
    na.rm = TRUE
  )
  
  # 计算p值（关键步骤！）
  z_scz <- atanh(sqrt(max(r2_scz, 1e-10)))
  z_ms <- atanh(sqrt(max(r2_ms, 1e-10)))
  steiger_se <- sqrt(1/(scz_N - 3) + 1/(ms_N - 3))
  steiger_z <- (z_scz - z_ms) / steiger_se
  steiger_pval <- 2 * pnorm(-abs(steiger_z))
  
  # 输出
  data.frame(
    id.exposure = "PGC",
    id.outcome = "ieu-b-18",
    exposure = "Schizophrenia || PGC",
    outcome = "Multiple sclerosis | id:ieu-b-18",
    snp_r2.exposure = r2_scz,
    snp_r2.outcome = r2_ms,
    correct_causal_direction = r2_scz > r2_ms,
    steiger_pval = steiger_pval
  )
}

# 运行
result <- quick_steiger_test()
cat("\n最终结果:\n")
print(result, row.names = FALSE)
##bp-MS
exposure_bp <- read.table("exposure_filtered_BP105.csv",sep=",",header = T)
head(exposure_bp)
write.csv(exposure_bp,file = "exposure_filtered_BP105.csv")
getwd()
outcome_MS <- read.csv("broken_MS_data.csv",header = T)
head(outcome_MS)
#计算eaf值
exposure_bp$EAF <- (20352 * exposure_bp$FRQ_A_20352 + 31358 * exposure_bp$FRQ_U_31358) / (20352 + 31358)
# 查看结果
head(exposure_bp[c("snp", "effect_allele", "other_allele", "FRQ_A_20352", "FRQ_U_31358", "EAF")])
outcome_MS$EAF <- 1 - outcome_MS$AF_reference
colnames(outcome_MS)
#得到harmonize
bp<-system.file("exposure_filtered_BP105.csv",package = "TwoSampleMR")  
head(exposure_bp)
library(TwoSampleMR)
MS_exp_dat<-read_exposure_data(filename = bp,sep = ",",snp_col = "snp",beta_col = "beta",
                               se_col = "se",effect_allele_col = "effect_allele",
                               other_allele_col = "other_allele",pval_col="pval",eaf_col = "EAF")
MS_exp_dat_clumped<-clump_data(MS_exp_dat,clump_kb = 10000,clump_r2 = 0.001,clump_p1 = 1,clump_p2 = 1,pop="EUR")
head(outcome_MS)
merged<-merge(MS_exp_dat_clumped,outcome_MS,by.x="SNP",by.y="V3")
write.csv(merged,"outcome_bp_MS105.csv")
outcome_dat<-read_outcome_data(snps=MS_exp_dat_clumped$SNP,
                               filename="outcome_bp_MS105.csv",sep = ",",snp_col = "SNP",
                               beta_col = "beta",
                               se_col = "se",
                               effect_allele_col = "A1",
                               other_allele_col = "A2",
                               eaf_col = "eaf",
                               pval_col="p")
harmonised_data<-harmonise_data(exposure_dat = MS_exp_dat_clumped,outcome_dat=outcome_dat)
write.csv(dat,"harmonised_bp_MS_data105.csv")
#方向检验
quick_steiger_test <- function() {
  # 参数
  bp_h2 <- 0.8118
  ms_h2 <- 0.1050
  bp_N <- mean(as.numeric(exposure_bp$Neff), na.rm = TRUE) * 2
  ms_N <- 112192.6
  
  # 快速计算平均值
  r2_bp <- mean(
    ((2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.exposure^2) /
       (2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.exposure^2 + 
          harmonised_data$se.exposure^2 * bp_N)) / bp_h2,
    na.rm = TRUE
  )
  
  r2_ms <- mean(
    ((2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.outcome^2) /
       (2 * harmonised_data$eaf.exposure * (1 - harmonised_data$eaf.exposure) * harmonised_data$beta.outcome^2 + 
          harmonised_data$se.outcome^2 * ms_N)) / ms_h2,
    na.rm = TRUE
  )
  
  # 计算p值（关键步骤！）
  z_bp <- atanh(sqrt(max(r2_bp, 1e-10)))
  z_ms <- atanh(sqrt(max(r2_ms, 1e-10)))
  steiger_se <- sqrt(1/(bp_N - 3) + 1/(ms_N - 3))
  steiger_z <- (z_bp - z_ms) / steiger_se
  steiger_pval <- 2 * pnorm(-abs(steiger_z))
  
  # 输出
  data.frame(
    id.exposure = "PGC",
    id.outcome = "ieu-b-18",
    exposure = "bipolar disorder || PGC",
    outcome = "Multiple sclerosis | id:ieu-b-18",
    snp_r2.exposure = r2_bp,
    snp_r2.outcome = r2_ms,
    correct_causal_direction = r2_bp > r2_ms,
    steiger_pval = steiger_pval
  )
}

# 运行
result <- quick_steiger_test()
cat("\n最终结果:\n")
print(result, row.names = FALSE)
#计算F值
harmonised_data$F <- (harmonised_data$beta.exposure / harmonised_data$se.exposure)^2
write.csv(harmonised_data,"harmonised_scz_MS_F_data.csv")
#mrpresso
harmonised_data <- read.csv("harmonised_SCZ_MS_data105.csv",header = T)
head(harmonised_data)
mr_presso(BetaOutcome ="beta.outcome", BetaExposure = "beta.exposure", SdOutcome ="se.outcome", SdExposure = "se.exposure", 
          OUTLIERtest = TRUE,DISTORTIONtest = TRUE, data = harmonised_data, NbDistribution = 1000,  
          SignifThreshold = 0.05)
harmonised_data <- read.csv("harmonised_bp_MS_data105.csv",header = T)
head(harmonised_data)
mr_presso(BetaOutcome ="beta.outcome", BetaExposure = "beta.exposure", SdOutcome ="se.outcome", SdExposure = "se.exposure", 
          OUTLIERtest = TRUE,DISTORTIONtest = TRUE, data = harmonised_data, NbDistribution = 1000,  
          SignifThreshold = 0.05)
harmonised_data <- read.csv("harmonised_MS_panic_data105.csv",header = T)
head(harmonised_data)
mr_presso(BetaOutcome ="beta.outcome", BetaExposure = "beta.exposure", SdOutcome ="se.outcome", SdExposure = "se.exposure", 
          OUTLIERtest = TRUE,DISTORTIONtest = TRUE, data = harmonised_data, NbDistribution = 1000,  
          SignifThreshold = 0.05)
#留一法分析
hdat <- read.csv("harmonised_SCZ_MS_data105.csv",header = TRUE)
leaveoneout_results <- mr_leaveoneout(hdat, parameters = default_parameters(), method = mr_ivw)
leaveoneout_plot <- mr_leaveoneout_plot(leaveoneout_results)
ggsave(leaveoneout_plot,filename = "leaveoneout_plot_bp_MS105.png", width = 8, height = 16 )