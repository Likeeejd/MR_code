{library(TwoSampleMR) # version 0.5.6
library(tidyverse) # version 1.3.2
library(readxl) # version 1.4.1
library(writexl) # version 1.4.2
library(phenoscanner) # version???
library(forestplot) # version 3.1.1
library(RVAideMemoire) # version 0.9-81-2
library(coloc) # version 5.1.0
library(scales) # version 1.2.1
library(rstatix) # version 0.7.1
library(locuscomparer) # version 1.0.0
}

# Table 2: Phenoscanner ---------------------------------------------------

mr_phenoscanner <- function(dat, 
                            catalog = c("GWAS", "eQTL", "pQTL", "mQTL", "methQTL"),
                            pvalue = 5e-08,
                            proxies = "EUR", 
                            r2 = 0.8,
                            build = 37) #查询的基因组版本， 默认37 
{
  stopifnot("SNP" %in% names(dat)) #检查dat 数据框是否包含SNP的列
  
  snpquery <- unique(dat$SNP) #从dat中提取唯一值 ，确保每个SNP只查询一次 
  query_limit <- ceiling(0.01*length(snpquery)) #限制每次查询的SNP数目
  
  query_res <- list()
  for (i in 1:query_limit) {
    lo_i <- 100*i - 99
    up_i <- min(100*i,length(snpquery))
    snp_i <- snpquery[lo_i:up_i]
    print(paste0("Searching for ", snp_i))
    
    for (catalogue in catalog) { #循环遍历catalog向量中的每个目录类型
      query_i <- try(
        phenoscanner::phenoscanner( #phenoscanner函数进行查询。该函数使用snp_i作为查询SNP集合，catalogue作为目录类型，
          snpquery = snp_i, catalogue = catalogue,
          proxies = proxies, pvalue = pvalue, r2 = r2, build = build)
      )
      if(!"try-error" %in% class(query_i))
      {
        if("results" %in% names(query_i))
        {
          query_i <- list(query_i$results)
          names(query_i) <- catalogue #指定名称为当前目录类型（catalogue
          query_res <- append(query_res, query_i) #append函数将query_i列表追加到query_res列表中
        }
      }
    }
  }
  
  return(query_res)
}

## "GWAS", "eQTL", "pQTL", "mQTL", "methQTL" 扫描4种分类
# 查询结果
pleio_pheno <- mr_phenoscanner(table1) # the key information is the SNP column

### 细节待修改！！！ ----- 
pleio_pheno_summary_raw <- pleio_pheno$GWAS %>%  #从pleio_pheno对象中提取"GWAS"目录类型的查询结果。
  mutate(catalog = "GWAS") %>%  #mutate函数添加一个名为"catalog"的新列，并将其值设置为"GWAS"
  bind_rows(pleio_pheno$pQTL%>%  #查询结果提取出来
              mutate(catalog = "pQTL")) %>%  #将"catalog"列设置为"pQTL"
  bind_rows(pleio_pheno$mQTL%>% 
              mutate(catalog = "mQTL")) %>% 
  filter(p != "NA",
         ancestry %in% c("Mixed", "European")) %>%  #仅保留"p"列不为"NA"且"ancestry"列的值为"Mixed"或"European"的行
  left_join(table1_plasma %>%  # 将table1_plasma 进行左连接 
              #bind_rows(table1_csf) %>% 
              dplyr::select(exposure, Tissue:eaf.exposure) %>%  #从Tissue到eaf.exposure之间的所有列
              rename(snp = SNP), #使用rename函数将列名SNP重命名为snp
            by = "snp") %>% 
  mutate(across(p, as.numeric)) %>% #p列中的数据进行转换，将其转换为数值型（as.numeric函数）
  group_by(trait, pmid) %>%  #对数据框按照trait和pmid列进行分组
  filter(p == min(p)) %>% #筛选出在每个组中具有最小p值的行。只保留满足条件的行，即p值等于该组中最小的p值
  ungroup() %>%  #取消数据框的分组状态，将其恢复为未分组的形式
  #使用select函数选择指定的列，
  dplyr::select(trait, Tissue,Protein = exposure, UniProt, snp, ref_a1, ref_a2, effect_allele.exposure:eaf.exposure, proxy, r2, rsid, a1, a2, pmid:p,catalog) %>% 
  #创建一个名为ref_a1f的新列，ref_a1 == effect_allele.exposure，如果满足条件，则将eaf.exposure赋值给ref_a1f列
  mutate(ref_a1f = ifelse(ref_a1 == effect_allele.exposure, eaf.exposure, 1- eaf.exposure),
         ref_a1f_reliability = ifelse((ref_a1 == effect_allele.exposure&ref_a2 == other_allele.exposure)|
                                        (ref_a2 == effect_allele.exposure&ref_a1 == other_allele.exposure),
                                      "high", "low")) %>% 
  #满足条件，则将字符串"high"赋值给ref_a1f_reliability列；如果不满足条件，则将字符串"low"赋值给ref_a1f_reliability列
  dplyr::select(trait, Tissue,Protein, UniProt, snp, effect_allele.exposure,ref_a1, ref_a2, ref_a1f,ref_a1f_reliability, proxy, r2, rsid, a1, a2, pmid:p,catalog) %>% 
  rename(effector = effect_allele.exposure, #进行重命名
         SNP = rsid,
         effect_allele = a1,
         other_allele = a2) %>% 
  unique() %>%  #去除数据框中的重复行
  rename(proxy_SNP = SNP,
         SNP = snp,
         pval = p) %>% 
  mutate(effect_allele = effector, #使用mutate函数创建一个名为effect_allele的新列，并将effector列的值赋给新列
         proxy_effect_allele = ifelse(effector == ref_a1, effect_allele, other_allele),
         beta = as.numeric(beta), #转换为数值型
         se = as.numeric(se),
         beta = ifelse(effector == ref_a1, beta, -beta), #满足条件，则保持beta列的值不变；如果不满足条件，则将beta列的值取相反数
         proxy_SNP = ifelse(proxy==0,NA,proxy_SNP),
         r2 = ifelse(proxy==0,NA,r2),
         proxy_effect_allele = ifelse(proxy==0,NA,proxy_effect_allele)) %>% 
  dplyr::select(Tissue:SNP,trait,catalog,effect_allele,proxy_SNP,r2,proxy_effect_allele,beta,se,pval,ancestry,pmid) %>% 
  filter(!trait %in% c("Blood protein levels",
                       "Blood metabolite levels",
                       "Fc receptor-like protein 3",
                       "Switch-associated protein 70",
                       "ICOS ligand",
                       "Sialic acid-binding Ig-like lectin 6",
                       "Low affinity immunoglobulin gamma Fc region receptor III-B",
                       "Microfibrillar-associated protein 2",
                       "Ubiquitin-like protein ISG15")) %>% 
  mutate(Protein = factor(Protein,  #创建一个名为Protein的新列，并将Protein列转换为因子型变量（factor函数）
                          levels = c("SWAP70","SIGLEC6","FCGR3B", 
                                     "ICOSLG","ISG15","MFAP2","FCRL3" ))) %>% 
  arrange(desc(Tissue), Protein) #进行排序。按Tissue列进行降序排序，然后在相同Tissue值的情况下，按照Protein列进行升序排序

# SWAP70  	Switch-associated protein 70   
# SIGLEC6 	Siglec-6    prot-c-2741_22_2    
# FCGR3B  Low affinity immunoglobulin gamma Fc region receptor III-B   
# ICOSLG  ICOS ligand  
# ISG15  	Ubiquitin-like protein ISG15   
# MFAP2   Microfibrillar-associated protein 2  
# FCRL3   Fc receptor-like protein 3  

writexl::write_xlsx(pleio_pheno_summary_raw,"pleio_pheno_summary_表型扫描结果.xlsx")



# Table 2: Steiger filtering ----------------------------------------------

#harmonised_csf_MS %>%
#  filter(SNP %in% table1_csf$SNP) %>% 
#  steiger_filtering()

harmonised_plasma_MS %>%
  filter(SNP %in% table1_plasma$SNP) %>% 
  steiger_filtering()



# Table 2/ Figure S1: Bidirectional MR ---------------------------------------------
### 准备 双向MR的输入数据 ---- 
# SWAP70  	Switch-associated protein 70   prot-a-2908  11 ：9769562
# SIGLEC6 	Siglec-6    prot-c-2741_22_2    19: 52025247
# FCGR3B  Low affinity immunoglobulin gamma Fc region receptor III-B   prot-a-1076  1:161508617
# ICOSLG  ICOS ligand  prot-a-1406 / prot-a-1405  21:45656774
# ISG15  	Ubiquitin-like protein ISG15   prot-a-1573 / prot-a-1574  1:950243
# MFAP2    Microfibrillar-associated protein 2   prot-a-1885  1: 17315425
# FCRL3   Fc receptor-like protein 3  prot-a-1081   1：157670816

## 提暴露数据
exp_data_RA <- try(extract_instruments(outcomes="ebi-a-GCST90013534", clump = TRUE, r2 = 0.001, 
                                     kb = 5000, access_token = NULL), silent = TRUE)
colnames(exp_data_RA)
exp_data_RA <- exp_data_RA %>% 
  filter(`pval.exposure`<5e-8,
         !(`chr.exposure`==6 & `pos.exposure` >26000000 & `pos.exposure` < 34000000))

writexl::write_xlsx(exp_data_RA,"genetic_instrument_exposure_RA.xlsx")

## 提结局数据 （蛋白当结局） 
id_outcome <- c("prot-a-2908","prot-c-2741_22_2","prot-a-1076","prot-a-1406","prot-a-1573","prot-a-1885","prot-a-1081")
snp_MS <- extract_outcome_data(
  snps = unique(exp_data_RA$SNP),
  outcomes = id_outcome)

snp_MS_sorted <- snp_MS[order(snp_MS$id.outcome), ]
table(snp_MS$id.outcome)

writexl::write_xlsx(snp_MS_sorted,"outcome_protein.xlsx")

### 读取开始分析 ---- 
bimr_snp_MS <- read_excel("genetic_instrument_exposure_RA.xlsx")
bimr_snp_protein <- read_excel("outcome_protein.xlsx")
bimr_harmonised_MS_protein <- harmonise_data(bimr_snp_MS, bimr_snp_protein)
bimr_mr_MS_protein <- mr(bimr_harmonised_MS_protein)

bimr_table <- bimr_mr_MS_protein %>% 
  mutate(method = factor(method,  #method 列转换为因子型变量 , #指定了因子水平的顺序
                         levels = c("Inverse variance weighted","MR Egger","Weighted median",
                                    "Simple mode","Weighted mode")), 
         outcome = factor(outcome, #转为因子型标量
                       levels = c("SWAP70","SIGLEC6","FCGR3B","ICOSLG","ISG15","MFAP2","FCRL3"))) %>%  #指定因子水平的顺序
  generate_odds_ratios() %>%  #该函数来自TwosampleMR包
  rename(Odds = or,Low = or_lci95,High = or_uci95) %>% #重命名，（左侧为最终命名） 
  mutate(ci = sprintf("%.2f (%.2f, %.2f)",Odds,Low,High), # "%.2f" 表示保留两位小数
                pval = as.numeric(pval),  #使用 sprintf() 函数将 Odds、Low 和 High 列的值格式化为字符串，并将结果保存在新的 ci 列中
                ci = ifelse(is.na(pval),NA,ci),
                pval = ifelse(pval<0.00001, scales::scientific(pval,digits = 3),sprintf("%.3f",pval))) %>%  #pval 格式化为科学计数法，并指定小数点后的位数为3
  dplyr::select(-exposure) %>%  #排除了 exposure 列
  rename(exposure = outcome) %>%  #重命名 outcome 命名为exposure 
  #arrange(exposure, method) %>%  # 按照exposure，Method进行排序 ,  排序后不对，后续调整！！ 
  dplyr::select(exposure,method,ci,pval,Odds:High) %>%  #选择列
  mutate(exposure = c(NA,NA,"SWAP70",NA,NA, #修改了 exposure 列的值
                      NA,NA,"SIGLEC6",NA,NA,
                      NA,NA,"FCGR3B",NA,NA,
                      NA,NA,"ICOSLG",NA,NA,
                      NA,NA,"ISG15",NA,NA,
                      NA,NA,"MFAP2",NA,NA,
                      NA,NA,"FCRL3",NA,NA)) %>% 
  add_title_for_table() #为数据框添加一个标题 （自定义函数，在主分析中加载） 

pdf(file="forestplot_bimr_RA_protein.pdf", width=15, height=20)
png(filename = "forestplot_bimr_RA_protein.png", width = 3000, height = 3000, res = 300)
 forestplot(labeltext = as.matrix(bimr_table[,c("exposure","method","ci","pval")]),
           mean=bimr_table$Odds,lower = bimr_table$Low,upper=bimr_table$High, 
           align = "l",
           is.summary = c(T,rep(c(F,F,F),12)),
           graph.pos = 3,
           hrzl_lines = list("2" = gpar(lty = 1,col = "black"),
                             "7" = gpar(lty = 1,col = "gray"),
                             "12" = gpar(lty = 1,col = "gray"),
                             "17" = gpar(lty = 1,col = "gray"),
                             "22" = gpar(lty = 1,col = "gray"),
                             "27" = gpar(lty = 1,col = "gray"),
                             "32" = gpar(lty = 1,col = "gray")),
           xlab = paste0(c("Lower ←  → Higher",paste0(rep("", 0),collapse = " ")),collapse = ""),
           zero = 1, #zero line
           graphwidth = unit(5,'cm'),
           colgap = unit(10,'mm'),
           lineheight = unit(6,'mm'), 
           col=fpColors(box='black',lines = 'black',zero = 'lightgray'),
           txt_gp=fpTxtGp(label=gpar(cex=0.85),ticks=gpar(cex=0.85),xlab=gpar(cex = 0.85)),
           xlog = F,
           xticks = c(0.5,1,2),
           clip = c(0.5, 2),
           xticks.digits = 2,
           lwd.xaxis = 1, 
           lwd.zero = 1,
           lwd.ci = 1,
           lty.ci = 1,
           ci.vertices = F,
           boxsize = 0.15,
           mar = unit(rep(0, times = 4), "mm"),
           new_page = T,
           fn.ci_norm = fpDrawNormalCI)
dev.off()

# Table 2/ Figure S2: Colocalization -----------------------------------------------
### 不运行 共定位 重点学习 -----
coloc_CSF_dat <- read_excel("coloc_CSF_dat.xlsx")
coloc_CD5L_dat <- coloc_CSF_dat %>% 
  filter(reliability.exposure == "high", exposure == "CD5L")
coloc_MMEL1_dat <- coloc_CSF_dat %>% 
  filter(reliability.exposure == "high", exposure == "MMEL1")
coloc_SLAMF7_dat <- coloc_CSF_dat %>% 
  filter(reliability.exposure == "high", exposure == "SLAMF7")

###不运行 根据tabole1_plasma , 对相应蛋白的原始文件进行提取 -----
library(data.table)
SIGLEC6_raw <- fread("/Users/zz/my_projects/药靶MR/协和药靶/data_RA/coloc_raw/2017suhre_SIGLEC6.tsv.gz")
col_names <- c("SeqID","exposure", "chr","SNP", "pos", "effect_allele","test","NEFF", "beta", "STAT", "p")
colnames(SIGLEC6_raw) <- col_names
SIGLEC6_raw <- SIGLEC6_raw[, -c(1, 7, 8)]
SIGLEC6_raw$exposure <- "SIGLEC6"
SIGLEC6_raw$se <- sqrt(((SIGLEC6_raw$beta)^2)/qchisq(SIGLEC6_raw$p,1,lower.tail=F))
SIGLEC6_raw$log(P) <- log(SIGLEC6_raw$p)

#NEFF: 有效样本量，表示对应位点的有效样本数量
#ESTIMATE: 估计值，表示对应位点的估计效应大小
#STAT: 统计量，表示对应位点的统计检验量

### 不运行 SIGLEC6 suhre 读取 
#read_delim("D:/Research/MS/X3293.2.gz", delim = "\t", 
#           escape_double = FALSE,  trim_ws = TRUE) %>% 
#  filter(`#chr`==19,
#         POS>52025247-1e6,
#         POS<52025247+1e6)

SIGLEC6_coloc <- SIGLEC6_raw %>% 
  filter(`chr`==19,
         pos>52025247-1e6,
         pos<52025247+1e6)
writexl::write_xlsx(SIGLEC6_coloc,"SIGLEC6_coloc.xlsx")

### 已运行 sun pqtl coloc 输入文件提取 ---- 
{suppressPackageStartupMessages(suppressWarnings({
    library(ieugwasr)
    library(gwasvcf)
    library(gwasglue)
    library(dplyr)
    library(gassocplot2)
    library(coloc)
  }))}

# SWAP70  	Switch-associated protein 70   prot-a-2908  11 ：9769562
# SIGLEC6 	Siglec-6    prot-c-2741_22_2    19: 52025247
# FCGR3B  Low affinity immunoglobulin gamma Fc region receptor III-B   prot-a-1076  1:161508617
# ICOSLG  ICOS ligand  prot-a-1406 / prot-a-1405  21:45656774
# ISG15  	Ubiquitin-like protein ISG15   prot-a-1573 / prot-a-1574  1:950243
# MFAP2    Microfibrillar-associated protein 2   prot-a-1885  1: 17315425
# FCRL3   Fc receptor-like protein 3  prot-a-1081   1：157670816
# 选最佳信号 并建立一个范围
#top变量中的第一个关联位点的染色体编号和位置信息，构建一个以该位点为中心、长度为1mb
chrpos <- paste0(11, ":", 9769562 - 1000000, "-", 9769562 + 1000000) ## SWAP70 
chrpos <- paste0(19, ":", 52025247 - 1000000, "-", 52025247 + 1000000) ## SIGLEC6 
chrpos <- paste0(1, ":", 161508617 - 1000000, "-", 161508617 + 1000000) # FCGR3B
chrpos <- paste0(21, ":", 45656774 - 1000000, "-", 45656774 + 1000000)# ICOSLG
chrpos <- paste0(1, ":", 950243 - 1000000, "-", 950243 + 1000000)# ISG15
chrpos <- paste0(1, ":", 17315425 - 1000000, "-", 17315425 + 1000000)# MFAP2 
chrpos <- paste0(1, ":", 157670816 - 1000000, "-", 157670816 + 1000000)# FCRL3  
chrpos

##提取、协调和格式化数据
#GWAS数据集'ebi-a-GCST007092'和蛋白质表达QTL数据集'prot-a-127'进行共定位分析
#chrompos参数指定了进行分析的基因组区间，即前面构建的chrpos变量
out <- ieugwasr_to_coloc(id1='prot-a-2908', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
# coloc 分析 （主要运行这个即可）
#计算不同基因间共定位的后验概率，并根据贝叶斯因子（Bayes Factor）判断不同假设之间的支持程度，从而确定是否存在共定位信号
res <- coloc::coloc.abf(out[[1]], out[[2]])
 
# FCRL3   Fc receptor-like protein 3  prot-a-1081   1：157670816
chrpos <- paste0(1, ":", 157670816 - 1000000, "-", 157670816 + 1000000)# FCRL3 
out <- ieugwasr_to_coloc(id1='prot-a-1081', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
FCRL3_coloc <- as.data.frame(out$dataset1)
FCRL3_coloc$exposure <- "SWAP70"
FCRL3_coloc$se <- sqrt(((SWAP70_coloc$beta)^2)/qchisq(SWAP70_coloc$pvalues,1,lower.tail=F))
FCRL3_coloc$log10_pval <- log(SWAP70_coloc$pvalues)
colnames(FCRL3_coloc)[3] <- "maf"
colnames(FCRL3_coloc)[1] <- "pval"
colnames(FCRL3_coloc)[7] <- "SNP"
colnames(FCRL3_coloc)[2] <- "samplesize"
writexl::write_xlsx(FCRL3_coloc,"FCRL3_coloc.xlsx")

##SIGLEC6  prot-c-2741_22_2   19: 52025247
chrpos <- paste0(19, ":", 52025247 - 1000000, "-", 52025247 + 1000000) ## SIGLEC6 
out <- ieugwasr_to_coloc(id1='prot-c-2741_22_2', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
SIGLEC6_coloc <- as.data.frame(out$dataset1)
SIGLEC6_coloc$exposure <- "SIGLEC6"
SIGLEC6_coloc$se <- sqrt(((SIGLEC6_coloc$beta)^2)/qchisq(SIGLEC6_coloc$pvalues,1,lower.tail=F))
SIGLEC6_coloc$log10_pval <- log(SIGLEC6_coloc$pvalues)
colnames(SIGLEC6_coloc)[3] <- "maf"
colnames(SIGLEC6_coloc)[1] <- "pval"
colnames(SIGLEC6_coloc)[7] <- "SNP"
colnames(SIGLEC6_coloc)[2] <- "samplesize"
writexl::write_xlsx(SIGLEC6_coloc,"SIGLEC6_coloc.xlsx")

# FCGR3B  Low affinity immunoglobulin gamma Fc region receptor III-B   prot-a-1076  1:161508617
chrpos <- paste0(1, ":", 161508617 - 1000000, "-", 161508617 + 1000000) ## FCGR3B 
out <- ieugwasr_to_coloc(id1='prot-a-1076', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
FCGR3B_coloc <- as.data.frame(out$dataset1)
FCGR3B_coloc$exposure <- "FCGR3B"
FCGR3B_coloc$se <- sqrt(((FCGR3B_coloc$beta)^2)/qchisq(FCGR3B_coloc$pvalues,1,lower.tail=F))
FCGR3B_coloc$log10_pval <- log(FCGR3B_coloc$pvalues)
colnames(FCGR3B_coloc)[3] <- "maf"
colnames(FCGR3B_coloc)[1] <- "pval"
colnames(FCGR3B_coloc)[7] <- "SNP"
colnames(FCGR3B_coloc)[2] <- "samplesize"
writexl::write_xlsx(FCGR3B_coloc,"FCGR3B_coloc.xlsx")

# ICOSLG  ICOS ligand  prot-a-1406 / prot-a-1405  21:45656774
chrpos <- paste0(21, ":", 45656774 - 1000000, "-", 45656774 + 1000000) ## ICOSLG 
out <- ieugwasr_to_coloc(id1='prot-a-1406', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
ICOSLG_coloc <- as.data.frame(out$dataset1)
ICOSLG_coloc$exposure <- "ICOSLG"
ICOSLG_coloc$se <- sqrt(((ICOSLG_coloc$beta)^2)/qchisq(ICOSLG_coloc$pvalues,1,lower.tail=F))
ICOSLG_coloc$log10_pval <- log(ICOSLG_coloc$pvalues)
colnames(ICOSLG_coloc)[3] <- "maf"
colnames(ICOSLG_coloc)[1] <- "pval"
colnames(ICOSLG_coloc)[7] <- "SNP"
colnames(ICOSLG_coloc)[2] <- "samplesize"
writexl::write_xlsx(ICOSLG_coloc,"ICOSLG_coloc.xlsx")

# ISG15  	Ubiquitin-like protein ISG15   prot-a-1573 / prot-a-1574  1:950243
chrpos <- paste0(1, ":", 1, "-", 950243 + 1000000) ## ISG15 
out <- ieugwasr_to_coloc(id1='prot-a-1573', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
ISG15_coloc <- as.data.frame(out$dataset1)
ISG15_coloc$exposure <- "ISG15"
ISG15_coloc$se <- sqrt(((ISG15_coloc$beta)^2)/qchisq(ISG15_coloc$pvalues,1,lower.tail=F))
ISG15_coloc$log10_pval <- log(ISG15_coloc$pvalues)
colnames(ISG15_coloc)[3] <- "maf"
colnames(ISG15_coloc)[1] <- "pval"
colnames(ISG15_coloc)[7] <- "SNP"
colnames(ISG15_coloc)[2] <- "samplesize"
writexl::write_xlsx(ISG15_coloc,"ISG15_coloc.xlsx")

# MFAP2    Microfibrillar-associated protein 2   prot-a-1885  1: 17315425
chrpos <- paste0(1, ":", 17315425 - 1000000, "-", 17315425 + 1000000) ## MFAP2 
out <- ieugwasr_to_coloc(id1='prot-a-1885', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
MFAP2_coloc <- as.data.frame(out$dataset1)
MFAP2_coloc$exposure <- "MFAP2"
MFAP2_coloc$se <- sqrt(((MFAP2_coloc$beta)^2)/qchisq(MFAP2_coloc$pvalues,1,lower.tail=F))
MFAP2_coloc$log10_pval <- log(MFAP2_coloc$pvalues)
colnames(MFAP2_coloc)[3] <- "maf"
colnames(MFAP2_coloc)[1] <- "pval"
colnames(MFAP2_coloc)[7] <- "SNP"
colnames(MFAP2_coloc)[2] <- "samplesize"
writexl::write_xlsx(MFAP2_coloc,"MFAP2_coloc.xlsx")


# FCRL3   Fc receptor-like protein 3  prot-a-1081   1：157670816
chrpos <- paste0(1, ":", 157670816 - 1000000, "-", 157670816 + 1000000) ## FCRL3 
out <- ieugwasr_to_coloc(id1='prot-a-1081', id2='ebi-a-GCST90013534', chrompos=chrpos,type1 = "quant",type2 = "cc")
res <- coloc::coloc.abf(out[[1]], out[[2]])
FCRL3_coloc <- as.data.frame(out$dataset1)
FCRL3_coloc$exposure <- "FCRL3"
FCRL3_coloc$se <- sqrt(((FCRL3_coloc$beta)^2)/qchisq(FCRL3_coloc$pvalues,1,lower.tail=F))
FCRL3_coloc$log10_pval <- log(FCRL3_coloc$pvalues)
colnames(FCRL3_coloc)[3] <- "maf"
colnames(FCRL3_coloc)[1] <- "pval"
colnames(FCRL3_coloc)[7] <- "SNP"
colnames(FCRL3_coloc)[2] <- "samplesize"
writexl::write_xlsx(FCRL3_coloc,"FCRL3_coloc.xlsx")


### 已运行 读取暴露数据，该暴露已选定区域  -----
SWAP70_coloc <- read_excel("SWAP70_coloc.xlsx")
SIGLEC6_coloc <- read_excel("SIGLEC6_coloc.xlsx")
FCGR3B_coloc <- read_excel("FCGR3B_coloc.xlsx")
ICOSLG_coloc <- read_excel("ICOSLG_coloc.xlsx")
ISG15_coloc <- read_excel("ISG15_coloc.xlsx")

MFAP2_coloc <- read_excel("MFAP2_coloc.xlsx")
FCRL3_coloc <- read_excel("FCRL3_coloc.xlsx")

## 读取后，把se 列转换为数值型 
library(dplyr)
{SWAP70_coloc <- SWAP70_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  SIGLEC6_coloc <- SIGLEC6_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  FCGR3B_coloc <- FCGR3B_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  ICOSLG_coloc <- ICOSLG_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  ISG15_coloc <- ISG15_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  MFAP2_coloc <- MFAP2_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
  FCRL3_coloc <- FCRL3_coloc %>%
  mutate(se = as.numeric(se),
         log10_pval = as.numeric(log10_pval))
}

# 剔除存在缺失值的行
{any(is.na(SWAP70_coloc))
SWAP70_coloc <- SWAP70_coloc[complete.cases(SWAP70_coloc), ]

any(is.na(SIGLEC6_coloc))
SIGLEC6_coloc <- SIGLEC6_coloc[complete.cases(SIGLEC6_coloc), ]

any(is.na(FCGR3B_coloc))
FCGR3B_coloc <- FCGR3B_coloc[complete.cases(FCGR3B_coloc), ]

any(is.na(ICOSLG_coloc))
ICOSLG_coloc <- ICOSLG_coloc[complete.cases(ICOSLG_coloc), ]

any(is.na(ISG15_coloc))
ISG15_coloc <- ISG15_coloc[complete.cases(ISG15_coloc), ]

any(is.na(MFAP2_coloc))
MFAP2_coloc <- MFAP2_coloc[complete.cases(MFAP2_coloc), ]

any(is.na(FCRL3_coloc))
FCRL3_coloc <- FCRL3_coloc[complete.cases(FCRL3_coloc), ]}



## 提取相应结局
extract_coloc_outcome_dat <- function(coloc_exposure_dat,
                                      outcome_id = "ebi-a-GCST90013534")
{
  coloc_outcome_dat <- 
    extract_outcome_data(snps = ,
                         outcomes = "ebi-a-GCST90013534",
                         proxies = F) %>% 
    mutate(chr.outcome = as.numeric(chr),
                  pos.outcome = as.numeric(pos),
                  outcome = "outcome", 
                  id.outcome = "ebi-a-GCST90013534")
  
  return(coloc_outcome_dat)
}


### 为什么 提这几个 （用暴露的区域，去提取结局相应的区域） 
coloc_MS_dat <- extract_outcome_data(snps = c(SWAP70_coloc$SNP,
                                              SIGLEC6_coloc$SNP,
                                              FCGR3B_coloc$SNP,
                                              ICOSLG_coloc$SNP,
                                              ISG15_coloc$SNP,
                                              MFAP2_coloc$SNP,
                                              FCRL3_coloc$SNP),
                                     outcomes = "ebi-a-GCST90013534",
                                     proxies = F) %>% 
  mutate(chr.outcome = as.numeric(chr),
         pos.outcome = as.numeric(pos),
         outcome = "Rheumatoid_arthritis", 
         id.outcome = "ebi-a-GCST90013534")


coloc_test <- function(exposure_dat,
                       outcome_dat,
                       type_exposure = "quant",
                       col_pvalues_exposure = "pval",
                       col_N_exposure = "samplesize",
                       col_MAF_exposure = "maf",
                       col_beta_exposure = "beta",
                       col_se_exposure = "se",
                       col_snp_exposure = "SNP",
                       sd_exposure = NA,
                       type_outcome = "cc",
                       col_pvalues_outcome = "pval.outcome",
                       col_N_outcome = "samplesize.outcome",
                       col_MAF_outcome = NA,
                       col_beta_outcome = "beta.outcome",
                       col_se_outcome = "se.outcome",
                       col_snp_outcome = "SNP",
                       prevalence_outcome = NA)
{
  cols_exposure <- c(col_pvalues_exposure,
                     col_N_exposure,
                     col_MAF_exposure,
                     col_beta_exposure,
                     col_se_exposure,
                     col_snp_exposure)
  cols_exposure <- cols_exposure[!is.na(cols_exposure)]
  
  cols_outcome <- c(col_pvalues_outcome,
                    col_N_outcome,
                    col_MAF_outcome,
                    col_beta_outcome,
                    col_se_outcome,
                    col_snp_outcome)
  cols_outcome <- cols_outcome[!is.na(cols_outcome)]
  
  stopifnot(all(cols_exposure %in% names(exposure_dat))) #用于检查cols_exposure中的所有元素是否都是exposure_dat的列名
  stopifnot(all(cols_outcome %in% names(outcome_dat))) 
  
  snp_overlap <- intersect(exposure_dat[[col_snp_exposure]],
                           outcome_dat[[col_snp_outcome]])
  snp_overlap <- unique(snp_overlap)  #提取暴露和结局中共同的SNP 
  
  exposure_dat <- exposure_dat[exposure_dat[[col_snp_exposure]] %in% snp_overlap,] #exposure_dat中的名为col_snp_exposure的列的值是否存在于snp_overlap向量中
  outcome_dat <- outcome_dat[outcome_dat[[col_snp_outcome]] %in% snp_overlap,]
  
  exposure_dat <- exposure_dat[order(exposure_dat[[col_snp_exposure]]),] #按该列 升序排列
  outcome_dat <- outcome_dat[order(outcome_dat[[col_snp_outcome]]),]
  
  exposure_list <- list()
  outcome_list <- list()
  
  for (i in 1:8) {
    list_element <- c("pvalues","N","MAF",
                      "beta","varbeta","snps",
                      "type","sdY")[i]  #循环的迭代范围是1到8，对应于list_element和col_element两个向量的索引
    col_element <- c(col_pvalues_exposure, col_N_exposure, col_MAF_exposure,
                     col_beta_exposure, col_se_exposure, col_snp_exposure,
                     type_exposure, sd_exposure)[i] #在每次迭代中，将根据索引获取对应的list_element和col_element的值
    if(!is.na(col_element)){
      if(list_element %in% c("type","sdY")) #条件判断语句首先检查list_element是否属于c("type","sdY")的其中一个元素
      {
        if(list_element=="sdY") col_element <- as.numeric(col_element)
        exposure_list[[list_element]] <- col_element
      }
      else #根据不同的list_element的取值，对exposure_list中的对应元素进行赋值
      {
        if(list_element == "varbeta") #为"varbeta"时，将exposure_dat[[col_element]]的平方赋给exposure_list中的"varbeta"元素
        {
          exposure_list[[list_element]] <- exposure_dat[[col_element]]*exposure_dat[[col_element]]
        }
        else
        {
          exposure_list[[list_element]] <- exposure_dat[[col_element]] #根据不同的list_element的取值，对exposure_list中的对应元素进行赋值
        }
      }
    }
  } #exposure_list逐渐填充了不同的元素值，最终得到一个完整的列表。
  
  
  for (j in 1:8) {
    list_element <- c("pvalues","N","MAF",
                      "beta","varbeta","snps",
                      "type","s")[j]
    col_element <- c(col_pvalues_outcome, col_N_outcome, col_MAF_outcome,
                     col_beta_outcome, col_se_outcome, col_snp_outcome,
                     type_outcome, prevalence_outcome)[j]
    if(!is.na(col_element)){
      if(list_element %in% c("type","s"))
      {
        if(list_element=="s") col_element <- as.numeric(col_element)
        outcome_list[[list_element]] <- col_element
      }
      else
      {
        if(list_element == "varbeta")
        {
          outcome_list[[list_element]] <- outcome_dat[[col_element]]*outcome_dat[[col_element]]
        }
        else
        {
          outcome_list[[list_element]] <- outcome_dat[[col_element]]
        }
      }
    }
  }
  
  coloc::coloc.abf(exposure_list,outcome_list, p1 = 1e-04, p2 = 1e-04,p12 = 1e-05)
}



# prevalence_outcome = ncase.outcome/ samplesize.outcome (就是计算患病率)
# prevalence_outcome = 14361/58284 = 0.246397
#SWAP70_coloc
#SIGLEC6_coloc
#FCGR3B_coloc
#ICOSLG_coloc
#ISG15_coloc
#MFAP2_coloc
#FCRL3_coloc



coloc_proteins_MS <- coloc_test(exposure_dat = SWAP70_coloc,
                                outcome_dat = coloc_MS_dat,
                                col_pvalues_outcome = NA, #结果变量的p-value列，这里设置为NA，表示使用数据框中的默认列。
                                prevalence_outcome = 0.246397)$summary %>% #coloc_test函数返回结果的summary部分。
  enframe() %>% mutate(exposure = "SWAP70") %>%  #enframe()函数将结果转换为数据框，并添加一个列来存储结果的名称。
  bind_rows( #mutate(exposure = "CD5L")函数在数据框中添加了一个名为exposure的列，并将其值设置为"CD5L"
    coloc_test(exposure_dat = SIGLEC6_coloc,
               outcome_dat = coloc_MS_dat,
               col_pvalues_outcome = NA,
               prevalence_outcome = 0.246397)$summary %>% 
      enframe() %>% mutate(exposure = "SIGLEC6")) %>% 
  bind_rows(
    coloc_test(exposure_dat = FCGR3B_coloc,
               outcome_dat = coloc_MS_dat,
               col_pvalues_outcome = NA,
               prevalence_outcome = 0.246397)$summary %>% 
      enframe() %>% mutate(exposure = "FCGR3B")) %>% 
  bind_rows(
    coloc_test(exposure_dat = ICOSLG_coloc, 
               col_N_exposure = NA, #使用数据框中的默认值
               col_MAF_exposure = NA,
               col_snp_exposure = "SNP",
               sd_exposure = 1, #设置为1
               outcome_dat = coloc_MS_dat,
               col_pvalues_outcome = NA,
               prevalence_outcome = 0.246397)$summary %>% 
      enframe() %>% mutate(exposure = "ICOSLG")) %>% 
  bind_rows(
    coloc_test(exposure_dat = ISG15_coloc,
               col_N_exposure = NA,
               col_MAF_exposure = NA,
               col_snp_exposure = "SNP",
               sd_exposure = 1,
               outcome_dat = coloc_MS_dat,
               col_pvalues_outcome = NA,
               prevalence_outcome = 0.246397)$summary %>% 
      enframe() %>% mutate(exposure = "ISG15")) %>% 
  bind_rows(
    coloc_test(exposure_dat = MFAP2_coloc,
               outcome_dat = coloc_MS_dat,
               col_pvalues_outcome = NA,
               prevalence_outcome = 0.246397)$summary %>% 
      enframe() %>% mutate(exposure = "MFAP2"))  %>% 
  bind_rows(
  coloc_test(exposure_dat = FCRL3_coloc,
             col_N_exposure = NA,
             col_MAF_exposure = NA,
             col_snp_exposure = "SNP",
             sd_exposure = 1,
             outcome_dat = coloc_MS_dat,
             col_pvalues_outcome = NA,
             prevalence_outcome = 0.246397)$summary %>% 
    enframe() %>% mutate(exposure = "FCRL3"))

#SWAP70
#SIGLEC6
#FCGR3B
#ICOSLG
#ISG15
#MFAP2
#FCRL3


coloc_proteins_MS <- coloc_proteins_MS %>% 
  pivot_wider(names_from = "name",values_from = "value") %>%  #将数据从长格式转换为宽格式 "name"列中的值将作为新列的名称，"value"列中的值将填充到相应的列中
  mutate(exposure = factor(exposure, #"exposure"列转换为因子型变量，并指定了因子水平的顺序
                           levels = c("SWAP70","SIGLEC6","FCGR3B",
                                      "ICOSLG","ISG15","MFAP2","FCRL3"))) %>% 
  arrange(exposure) %>%  #使用arrange()函数按照"exposure"列的顺序对数据进行排序
  mutate(PP.H3.abf = sprintf("%.3f",PP.H3.abf),
         PP.H4.abf = sprintf("%.3f",PP.H4.abf)) #mutate()函数对"PP.H3.abf"和"PP.H4.abf"两列进行格式化处理，保留三位小数

writexl::write_xlsx(coloc_proteins_MS,"coloc_result_7all.xlsx")

### 共定位画图 ----
coloc_plot <- function(exposure_dat = FCRL3_coloc,
                       exposure = "FCRL3",
                       col_snp_exposure = "SNP",
                       col_pvalues_exposure = "pval",
                       outcome_dat = coloc_MS_dat,
                       outcome = "RA",
                       col_snp_outcome = "SNP",
                       col_pvalues_outcome = "pval.outcome",
                       path = getwd(),
                       combine = FALSE,
                       legend = F)
{
  library(locuscomparer)
  
  snp_overlap <- intersect(exposure_dat[[col_snp_exposure]],
                           outcome_dat[[col_snp_outcome]]) #exposure_dat 数据框中的 SNP 列和 outcome_dat 数据框中的 SNP 列之间的交集
  snp_overlap <- unique(snp_overlap) #结果保存在 snp_overlap 变量中
  
  exposure_dat <- exposure_dat[exposure_dat[[col_snp_exposure]] %in% snp_overlap,] #只包含 SNP 列中的值与交集中的元素匹配的观测行
  outcome_dat <- outcome_dat[outcome_dat[[col_snp_outcome]] %in% snp_overlap,]
  
  exposure_dat <- exposure_dat[order(exposure_dat[[col_snp_exposure]]),] #按照SNP进行排序（小到大）
  outcome_dat <- outcome_dat[order(outcome_dat[[col_snp_outcome]]),]
  
  exposure_dat <- data.frame(
    rsid = exposure_dat[[col_snp_exposure]],
    pval = exposure_dat[[col_pvalues_exposure]]) #创建一个新的数据框，包含rsid,pval 两列
  
  outcome_dat <- data.frame(
    rsid = outcome_dat[[col_snp_outcome]],
    pval = outcome_dat[[col_pvalues_outcome]])
  
  write.table(exposure_dat,paste0(path,"/exposure_test.tsv"),sep = "\t",row.names = F,quote = F)
  write.table(outcome_dat,paste0(path,"/outcome_test.tsv"),sep = "\t",row.names = F,quote = F)
  #  locuscompare ： 用于比较和可视化两个基因座文件的结果
  p <- locuscompare(in_fn1 = paste0(path,"/outcome_test.tsv"),  
                    in_fn2 = paste0(path,"/exposure_test.tsv"), #指定了第二个基因座文件的路径和文件名
                    title1 = paste0(outcome," GWAS"),
                    title2 = paste0(exposure," pQTL"), #第二个基因座文件的标题，通常用于图表的标签
                    combine = combine, #表示是否将两个基因座文件的结果合并，默认为 FALSE，表示不合并
                    legend = F,
                    legend_position = "topleft"
                    )
                                      
  p
}

#SWAP70_coloc
#SIGLEC6_coloc
#FCGR3B_coloc
#ICOSLG_coloc
#ISG15_coloc
#MFAP2_coloc
#FCRL3_coloc

### outcome test 问题待解决 

### 共定位结果图
#gridExtra::grid.arrange() 函数用于将多个图表进行排列和组合
#pdf(file="coloc_plot-pQTL.pdf", width=10, height=10)
png(filename = "coloc_plot_pQTL.png", width = 3000, height = 3000, res = 300)
gridExtra::grid.arrange(
  coloc_plot(exposure_dat = SWAP70_coloc, exposure = "SWAP70",combine = F)$locuscompare+ggtitle("(A)"),
  coloc_plot(exposure_dat = SIGLEC6_coloc, exposure = "SIGLEC6",combine = F)$locuscompare+ggtitle("(B)"),
  coloc_plot(exposure_dat = FCGR3B_coloc, exposure = "FCGR3B",combine = F)$locuscompare+ggtitle("(C)"),
  coloc_plot(exposure_dat = ICOSLG_coloc, exposure = "ICOSLG",combine = F)$locuscompare+ggtitle("(D)"),
  coloc_plot(exposure_dat = ISG15_coloc, exposure = "ISG15",combine = F)$locuscompare+ggtitle("(E)"),
  coloc_plot(exposure_dat = MFAP2_coloc, exposure = "MFAP2",combine = F)$locuscompare+ggtitle("(F)"),
  coloc_plot(exposure_dat = FCRL3_coloc, exposure = "FCRL3",combine = F)$locuscompare+ggtitle("(G)"),
  nrow = 3, ncol = 3)
dev.off()


### 共定位结果图 2.0  assoc_plot 未解决！ ----- 
# SWAP70  	Switch-associated protein 70   prot-a-2908  11 ：9769562
# SIGLEC6 	Siglec-6    prot-c-2741_22_2    19: 52025247
# FCGR3B  Low affinity immunoglobulin gamma Fc region receptor III-B   prot-a-1076  1:161508617
# ICOSLG  ICOS ligand  prot-a-1406 / prot-a-1405  21:45656774
# ISG15  	Ubiquitin-like protein ISG15   prot-a-1573 / prot-a-1574  1:950243
# MFAP2    Microfibrillar-associated protein 2   prot-a-1885  1: 17315425
# FCRL3   Fc receptor-like protein 3  prot-a-1081   1：157670816
suppressPackageStartupMessages(suppressWarnings({
  library(gwasglue)
  library(dplyr)
  library(gassocplot)
  library(coloc)
}))
# SWAP70
chrpos <- paste0(11, ":", 9769562 - 1000000, "-", 9769562 + 1000000)
chrpos
out <- ieugwasr_to_coloc(id1='prot-a-2908', id2='ebi-a-GCST90013534', chrompos=chrpos)
res <- coloc::coloc.abf(out[[1]], out[[2]])
#plot
temp <- coloc_to_gassocplot(out)
gassocplot::stack_assoc_plot(temp$markers, temp$z, temp$corr, traits=temp$traits)
gassocplot::assoc_plot()

markers <- gassocplot2::test_assoc_plot
head(markers)
corr <- gassocplot2::test_corr # this is correlation not correlation squared and has to be ordered in the same way as the markers data frame
plot <- assoc_plot(markers, corr)


# Figure S3: Plasma-CSF correlation ---------------------------------------

spread_uniprot <- function(dat,
                           col_uniprot = "UniProt",
                           sep = ";")
{
  dat_output <- tibble()
  for (i in 1:nrow(dat)) {
    uniprot_i <- dat[i,][[col_uniprot]] %>% str_split(sep) %>% unlist()
    for (each_uniprot in uniprot_i) {
      dat_output_i <- dat[i,]
      dat_output_i[[col_uniprot]] <- each_uniprot
      dat_output <- dat_output %>% bind_rows(dat_output_i)
    }
  }
  dat_output
}


cor_csf_MS <- mr_csf_MS %>% 
  filter(method %in% c("Wald ratio","Inverse variance weighted")) %>% 
  left_join(pqtl_csf, by = "exposure") %>%
  spread_uniprot(sep = ", ") %>% 
  unique()


cor_plasma_MS <- mr_plasma_MS %>% 
  filter(method %in% c("Wald ratio","Inverse variance weighted")) %>% 
  left_join(pqtl_plasma, by = "exposure") %>% 
  spread_uniprot() %>% 
  unique()



to_upper_initial <- function(x){
  s <- strsplit(x, "")[[1]]
  paste0(c(toupper(s[1]), s[2:length(s)]),collapse = "")
}


local_cor_test <- function(data, 
                           ...,
                           vars = NULL,
                           vars2 = NULL,
                           alternative = "two.sided",
                           method = "pearson",
                           conf.level = 0.95,
                           use = "pairwise.complete.obs")
{
  
  data$var1 <- data[[as.character(substitute(vars))]]
  data$var2 <- data[[as.character(substitute(vars2))]]
  
  
  cor_output <- rstatix::cor_test(data,
                                  vars = var1, vars2 = var2,
                                  alternative = alternative,
                                  method = method,
                                  conf.level = conf.level,
                                  use = use)
  if(method == "spearman")
  {
    conf <- RVAideMemoire::spearman.ci(var1 = data$var1, 
                                       var2 = data$var2, 
                                       nrep = 1000, 
                                       conf.level = conf.level)
    cor_output$conf.low <- conf$conf.int[1]
    cor_output$conf.high <- conf$conf.int[2]
  }
  return(cor_output)
}



correlation_bbb <- function(dat1 = table1_Plasma_cor, 
                            dat2 = table1_CSF_cor,
                            p_threshold = 1, title_text = "(A)",method = "pearson")
{
  cor_plasma <- dat1 %>% 
    filter(pval < p_threshold)
  cor_csf <- dat2 %>% 
    filter(pval < p_threshold)
  intersect_uniprot <- intersect(cor_plasma$UniProt, cor_csf$UniProt)
  
  cor_both_protein <- cor_plasma %>% 
    bind_rows(cor_csf) %>% 
    filter(UniProt %in% intersect_uniprot) %>% 
    mutate(b_se = paste0(b,"_",se)) %>% 
    dplyr::select(UniProt, Tissue, b_se) %>% 
    unique()  %>% 
    pivot_wider(names_from = "Tissue", values_from = "b_se") %>% 
    mutate(b.csf = str_split(CSF,"_") %>% map(1) %>% unlist() %>% as.numeric(),
           se.csf = str_split(CSF,"_") %>% map(2) %>% unlist() %>% as.numeric(),
           b.plasma = str_split(Plasma,"_") %>% map(1) %>% unlist() %>% as.numeric(),
           se.plasma = str_split(Plasma,"_") %>% map(2) %>% unlist() %>% as.numeric()) 
  
  cor_label <- cor_both_protein %>% 
    local_cor_test(vars = b.csf, vars2 = b.plasma, method = method) %>% 
    mutate(cor_ci = sprintf("%.3f (%.3f, %.3f)",cor, conf.low, conf.high)) %>% 
    mutate(cor_text = paste0(to_upper_initial(method),"'s r (95% CI):\n", cor_ci)) %>% 
    pull(cor_text)
  
  p <- cor_both_protein %>% 
    ggplot(aes(x = b.csf, y = b.plasma))+
    geom_point(color = "black")+ 
    geom_vline(xintercept = 0, linetype = 2, color = "#B80000")+
    geom_hline(yintercept = 0, linetype = 2, color = "#B80000") +
    geom_errorbar(aes(ymin = b.plasma - 1.96*se.plasma, 
                      ymax = b.plasma + 1.96*se.plasma), 
                  colour = "grey60", width = 0, size = 0.2) + 
    geom_errorbarh(aes(xmin = b.csf - 1.96*se.csf, 
                       xmax = b.csf + 1.96*se.csf), 
                   colour = "grey60", height = 0, size = 0.2)+
    theme_classic() +
    theme(panel.grid = element_blank(),
          axis.text = element_text(color = "black"),
          axis.title = element_text(color = "black"))+
    labs(title = title_text,
         x = "ln(OR): CSF",
         y = "ln(OR): Plasma")+
    annotate(
      "text", label = cor_label,
      x = -1.5, y = 0.25, size = 3, colour = "black"
    )
  
  plot(p)
}

correlation_bbb_step <- function(dat1 = table1_Plasma_cor, 
                                 dat2 = table1_CSF_cor,
                                 start = 1, step = 0.05, end = 0.05, 
                                 title_text = "(B)", method = "pearson")
{
  p_matrix <- tibble()
  p_threshold <- start
  while(p_threshold >= end)
  {
    cor_plasma <- dat1 %>% 
      filter(pval < p_threshold)
    cor_csf <- dat2 %>% 
      filter(pval < p_threshold)
    intersect_uniprot <- intersect(cor_plasma$UniProt, cor_csf$UniProt)
    
    cor_both_protein <- cor_plasma %>% 
      bind_rows(cor_csf) %>% 
      filter(UniProt %in% intersect_uniprot)
    if(nrow(cor_both_protein)>0)
    {
      cor_both_protein <-  cor_both_protein %>% 
        mutate(b_se = paste0(b,"_",se)) %>% 
        dplyr::select(UniProt, Tissue, b_se) %>% 
        unique()  %>% 
        pivot_wider(names_from = "Tissue", values_from = "b_se") %>% 
        mutate(b.csf = str_split(CSF,"_") %>% map(1) %>% unlist() %>% as.numeric(),
               se.csf = str_split(CSF,"_") %>% map(2) %>% unlist() %>% as.numeric(),
               b.plasma = str_split(Plasma,"_") %>% map(1) %>% unlist() %>% as.numeric(),
               se.plasma = str_split(Plasma,"_") %>% map(2) %>% unlist() %>% as.numeric()) 
      
      cor_matrix <- cor_both_protein %>% 
        local_cor_test(vars = b.csf, vars2 = b.plasma, method = method) %>% 
        dplyr::select(cor, conf.low, conf.high) %>% 
        mutate(p_level = p_threshold,n = nrow(cor_both_protein))
      
      p_matrix <- p_matrix %>% bind_rows(cor_matrix)
    }
    p_threshold <- p_threshold-step
  }
  print(p_matrix)
  p <- p_matrix %>% 
    ggplot(aes(x = p_level, y = cor, label = n))+
    geom_point(color = "black")+ 
    geom_hline(yintercept = 0, linetype = 2, color = "#B80000") +
    geom_errorbar(aes(ymin = conf.low, 
                      ymax = conf.high), 
                  colour = "grey60", width = 0, size = 0.2) + 
    theme_classic() +
    theme(panel.grid = element_blank(),
          axis.text = element_text(color = "black"),
          axis.title = element_text(color = "black"))+
    labs(title = title_text,
         x = "P value threshold",
         y = paste0(to_upper_initial(method),"'s r"))+
    geom_text(aes(x = p_level + 0.025),size = 2)
  plot(p)
}



gridExtra::grid.arrange(
  correlation_bbb(cor_plasma_MS, cor_csf_MS, method = "spearman"),
  correlation_bbb_step(cor_plasma_MS, cor_csf_MS, method = "spearman"),
  ncol = 2,nrow = 1)



# Figure S4 ---------------------------------------------------------------

ppi_list_csf <- mr_csf_MS %>% 
  filter(pval < 0.05) %>% 
  filter(method %in% c("Wald ratio","Inverse variance weighted")) %>% 
  pull(id.exposure) %>% 
  paste0(collapse = "\n") %>% 
  cat()


ppi_list_plasma <- mr_plasma_MS %>% 
  filter(pval < 0.05) %>%  #只保留 pval 小于 0.05 的行。
  filter(method %in% c("Wald ratio","Inverse variance weighted")) %>% #只保留这两个方法
  pull(exposure) %>% #提取该值
  paste0(collapse = ";") %>%  #将提取的 id.exposure 列值按分号进行拼接，生成一个分号分隔的字符串
  str_split(";") %>%  #将分号分隔的字符串拆分为一个字符向量列表。
  unlist() %>%  # 将字符向量列表转换为单个的字符向量
  paste0(collapse = "\n") %>%  #将字符向量按换行符拼接成一个多行字符串
  cat()

# Then paste data to https://cn.string-db.org/cgi/
# Further process with PhotoShop


#### venn 维恩图，热图  ----- 
library(dplyr)
library(ggplot2)
library(ggvenn)

pqtl <- c("SWAP70_p","SIGLEC6_p","ICOSLG_p","ISG15","FCRL3_p")
pqtl <- c("SWAP70","SIGLEC6","ICOSLG","ISG15","FCRL3")
eqtl <- c("SWAP70","SIGLEC6","ICOSLG","ISG15","FCRL3")

x <- list(pQTL = pqtl, eQTL = eqtl)

pdf("/Users/zz/Downloads/DEG/result/Machine/RF-Lasso_venn.pdf",height = 25,width = 25)
ggvenn(x,
       columns = NULL,
       show_elements = T,
       show_percentage = F,
       fill_color = c("#CD7A8E","#7B9DBE"),
       fill_alpha = 0.5,
       stroke_color = "black",
       stroke_alpha = 1,
       stroke_size = 5,
       stroke_linetype = "solid",
       set_name_color = "black",
       set_name_size = 20,
       text_color = "black",
       text_size = 15,
       label_sep = ",")
dev.off()





### 利用GTEx v8 进行转录组水平的验证
DPP3 <- get_GTEx_V8_significant_variant_gene_pairs_data(
  "FCRL3",
  tissue = "Whole_Blood",
  cross_tissue = FALSE,
  pval = 5e-08,
  build = 38
)
dat0.001 <- clump_data(DPP3, clump_r2 = 0.001)


snp_MS <- extract_outcome_data(
  snps = unique(dat0.001$SNP),
  outcomes = "ebi-a-GCST90013534")

dat0 <- harmonise_data(
  exposure_dat = dat0.001,
  outcome_dat = snp_MS)

dat <- subset(dat0, dat0$mr_keep == TRUE)
### eqtl MR 分析， 保存结果
mr_plasma_MS_0.001 <- mr(dat0) ## 提取5个 基因后分析


#########################################################
################## 单细胞数据 处理 #####################
{
  library(Seurat)
  library(tidyverse)
  library(magrittr)
  library(ggsci)
  library(RColorBrewer)
  library(ggpubr)
  library(data.table)
  library(patchwork)
  set.seed(12345)}
options(stringsAsFactors=F)
library(Seurat)
library(SeuratDisk)
library(SeuratData)

srsc <- LoadH5Seurat("/Volumes/zzData/scRNA_MR/NY_scRNA_seurat.h5seurat")
srsc <- scRNA.counts


UMAPPlot(object = srsc, label = TRUE) + scale_color_igv() + 
  theme(plot.title = element_text(face = "bold"))
ggsave(file="UMAP1.pdf",width=9.5,height=7)

DimPlot(srsc, reduction = "umap",label = F,group.by = "Celltype")
library(ggrepel)

## Step 01. 获取UMAP坐标信息
umap <- srsc@reductions$umap@cell.embeddings %>% as.data.frame

#Step 02. 获取与坐标对应的细胞类型
cellType <- srsc@active.ident %>% as.data.frame %>%
  `colnames<-` ("Cell_type")

###### UMAP #####################3
srsc <- scRNA.counts
plot3 <- UMAPPlot(object = srsc, label = F)+
  #NoLegend()+
  labs(x = "UMAP1", y = "UMAP2") +
  #theme(aspect.ratio = 1)+
  #scale_color_igv()+
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        #plot.title = element_text(hjust = 0.5), #这一行使得标题居中
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

  

library(ggsci)
library(ggplot2)
#nature版本
plot4 = plot3 + scale_color_npg()
plot4 = plot3 + scale_color_igv()
plot4 = plot3 +scale_color_lancet()
plot4 = plot3 +scale_color_nejm()
plot4 = plot3 +scale_color_jama()
plot4 = plot3 +scale_color_aaas()
#plot4 <- plot3
plot4

### 显示特定基因 
cols = c("gray", "coral2")
plot9 <- FeaturePlot(srsc, features = 'FCRL3',cols = cols, pt.size = 1)+  
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))#加边框 
plot9

color <- c('lightgrey', 'blue','seagreen2')#设置颜色  
plot8 <- FeaturePlot(srsc, features = 'FCRL3',cols = color, pt.size = 1)+  
  #theme(aspect.ratio = 1)+
  labs(x = "UMAP1", y = "UMAP2") +
  theme(panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid"))#加边框 
plot8

library(cowplot)
plot_grid(plot4,plot8)

###### 小红书 UMAP 
MarkerGroup=apply(targetGeneExpr.df,1,maxGene)
myScRNAseq$MarkerGroup=MarkerGroup#从Nature图偷取颜色
mycol=c("#F3E08E","#4B43B1","#348A32","#7B2CA5","#D87390","#35A7CC","#CA9059","#D4334B","#D6A2A0","#846EA7","#A8A885","#DDC5B2","#CCCCCC")
####画图
DimPlot (srsc, group.by = "Celltype", cols=mycol, raster =FALSE) &NoAxes () &theme (plot.title = element_blank())

#################OA-CTRL UMAP 美化 -------------- 
#提取细胞类型信息 “labels”
data1 <- srsc@meta.data
table(data1$Celltype)
#提取x、y轴需要的数据 UMAP_1、UMAP_2
data2 <- srsc@reductions[["umap"]]@cell.embeddings%>%as.data.frame()
#数据合并
mydata <- merge(data2,data1[,c(1,5,ncol(data1))],by=0,all.x = T)%>%
  column_to_rownames("Row.names")
mydata$Celltype <- gsub("_"," ",mydata$Celltype)

# 设置文本位置，这里设置中位数为例
median_df <- mydata %>% group_by(Celltype) %>%
  summarise(median.1 = median(UMAP_1),
            median.2 = median(UMAP_2)) 
head(median_df) 

# set colors
sort(unique(mydata$Celltype))
cellcolors <- c("#0072B5FF","#8B0000","#E18727FF","#800080","#BC3C29FF","#20854EFF")
mycol=c("#F3E08E","#4B43B1","#348A32","#7B2CA5","#D87390","#35A7CC","#CA9059","#D4334B","#D6A2A0","#846EA7","#A8A885","#DDC5B2","#CCCCCC")

ggplot(mydata,aes(UMAP_1,UMAP_2,col= Celltype))+
  geom_point(size=0.01)+
  scale_colour_manual(values = mycol)+
  stat_ellipse(mapping=aes(group = Celltype,colour =Celltype), #分组边界圈
               geom = "path", # other: polygon
               linetype = 2,
               size=0.6, 
               alpha=0.5)+
  ggrepel::geom_text_repel(data = median_df,
                           aes(median.1,median.2, label =Celltype), #文字注释：位置+内容
                           size=6,
                           color= "gray20",
                           min.segment.length = 0)+
  theme_cowplot()+
  theme(legend.position="none",
        axis.title = element_text(size = 16),
        axis.text = element_text(colour = 'black',size = 14)) 

##计算每个亚群散点的中位数，作为图中标签的坐标
label <- srsc %>%
  group_by(srsc$Celltype)%>%
  summarise(tSNE_1 = median(tSNE_1))
head(label)

###########################
##############小提琴图 ##################
hubGenes="FCRL3"

table(srsc$Celltype)
# 绘制小提琴图
# 重新调整"Celltype"列的因子水平
srsc$Celltype <- factor(srsc$Celltype, levels = c("B_cells", "T_cells", "NK_cells", "Monocytes", "DC"))

# 创建小提琴图
VlnPlot(srsc, features = hubGenes, assay = "RNA",
        group.by = "Celltype" , pt.size = 0.1) +
  NoLegend() +
  xlab("FCRL3")

pdf(file="05.hubGeneViolin.pdf", width=30, height=20)
vln <- VlnPlot(srsc, features = hubGenes,assay = "RNA",
               group.by = "Celltype" , pt.size = 0.1) +
  NoLegend() +
  xlab("FCRL3")
dev.off()

VlnPlot(srsc, features = hubGenes,assay = "RNA",
        split.by = "batch" , pt.size = 0.1)

DotPlot(srsc, features = hubGenes, assay = "SCT", split.by = "batch")

dot <- DotPlot(srsc, features = hubGenes, assay = "SCT", group.by = "Celltype") + theme_bw() + 
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(hjust = 0.5, vjust = 0.5, size = rel(1.5), face = "plain"), 
    axis.text.y = element_text(hjust = 0.5, vjust = 0.5, size = rel(1.5), face = "plain")
  ) +
  scale_color_gradientn(values = seq(0,1,0.2), colors = c('#330066','#336699','#66CC66','#FFCC33')) +
  labs(x = NULL, y = NULL) + guides(size = guide_legend(order = 3))



# Add titles and adjust their positions to the top left
plot4 <- plot4 + ggtitle("A") + theme(plot.title = element_text(hjust = 0, size = 14, face = "bold"))
plot8 <- plot8 + ggtitle("B                  Expression level") + theme(plot.title = element_text(hjust = 0, size = 14, face = "bold"))
vln <- vln + ggtitle("C") + theme(plot.title = element_text(hjust = 0, size = 14, face = "bold"))
dot <- dot + ggtitle("D") + theme(plot.title = element_text(hjust = 0, size = 14, face = "bold"))

# Arrange the plots
png(filename = "/Users/zz/my_projects/药靶MR/协和药靶/data_RA/drug_RA_Arthritis and Rheumatology/Figures/Supplementary Fiugre4.png", width = 3000, height = 3000, res = 300)
gridExtra::grid.arrange(
  plot4,
  plot8,
  vln,
  dot,
  nrow = 2, ncol = 2
)
dev.off()




