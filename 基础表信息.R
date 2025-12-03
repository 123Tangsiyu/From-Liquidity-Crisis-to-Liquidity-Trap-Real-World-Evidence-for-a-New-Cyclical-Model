rm(list = ls()) # 清空工作区

# ===============================
# 🔹 载入包
# ===============================
library(dplyr)
library(ggplot2)
library(lubridate)

# ===============================
# 🔹 设置工作路径与读取数据
# ===============================
setwd("D:/pythonProject/DATA_LIB/HCT_红细胞宽度/DATA_B/流动性陷阱/数据") 
imp_data <- read.csv("row_data2.csv", stringsAsFactors = FALSE)

names(imp_data)[names(imp_data) == "X"] <- "id"
imp_data$DATASET <- as.factor(imp_data$DATASET)
imp_data$Final_MARK <- as.factor(imp_data$Final_MARK)

Longdata <- read.csv("rbc_hct_io_his2.csv", stringsAsFactors = FALSE) %>%
  select(stay_id, admit_time, check_time, LAST_DAY, HCT, net_io, total_io,
         Hb, Rbc, Tb, Alb, Osm, neutrophil, lymphocyte, mcv, mchc, Pla, wbc, Lac) %>%
  mutate(
    admit_time = as.POSIXct(admit_time, format = "%Y/%m/%d %H:%M"),
    check_time = as.POSIXct(check_time, format = "%Y/%m/%d %H:%M"),
    LAST_DAY   = as.POSIXct(LAST_DAY, format = "%Y/%m/%d %H:%M"),
    time1 = as.numeric(difftime(check_time, admit_time, units = "hours")),
    time2 = as.numeric(difftime(LAST_DAY, check_time, units = "hours")),
    time3 = as.numeric(difftime(LAST_DAY, admit_time, units = "hours")),
    HCT = HCT / 100,
    Mchc = if_else(HCT > 0, Hb / HCT, NA_real_),
    Bili_Hb_ratio = Tb / Hb,
    Ywbc = wbc / Rbc,
    Ylac = Lac / Rbc,
    inflation_rate = (1 - HCT) / HCT
  )
Longdata$stay_id <-as.character(Longdata$stay_id)
# ===============================
# 🔹 合并患者信息与检测数据
# ===============================
Longdata_me <- imp_data %>%
  filter(stay_id %in% Longdata$stay_id) %>%
  left_join(Longdata, by = "stay_id") %>%
  mutate(
    D7d = ifelse(time3 <= 7*24 & DEATH == 1, 1, 0),
    id = as.numeric(factor(stay_id))
  )

# ===============================
# 🔹 清洗与筛选关键数据
# ===============================
Lc_data <- Longdata_me %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id) %>%
  filter(dplyr::n() >= 3) %>%
  filter(time1 <= 7*24) %>%
  mutate(
    # ==== 标记关键时间点 ====
    MARK_first = if_else(row_number() == 1, 1, 0),
    MARK_last7d = if_else(row_number() == max(row_number(), na.rm = TRUE), 1, 0)
  ) %>%
  filter(any(total_io/weight > 1000*0.1, na.rm = TRUE) ) %>%
  filter(dplyr::n() >= 3) %>%
  ungroup()
# ===============================
# 🔹 定义阶段 stage（基于 inflation_rate 最大的有效点）
# ===============================

Lc_stage_final <- Lc_data %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id) %>%
  mutate(io_ratio = total_io / weight,
         valid_point = io_ratio > 1000*0.1) %>%
  group_modify(~ {
    df <- .x
    n <- nrow(df)
    # 基准点：满足 valid_point 且 inflation_rate 最大的最早出现点
    inflation_valid <- ifelse(df$valid_point, df$inflation_rate, NA_real_)
    max_inflation <- suppressWarnings(max(inflation_valid, na.rm = TRUE))
    base_idx <- suppressWarnings(min(which(df$inflation_rate == max_inflation & df$valid_point)))
    if (length(base_idx) == 0 || is.na(base_idx)) return(df[0, ])  # 返回空 df 而不是 NULL
    stage <- rep(NA, n)
    # 向前搜索：连续上升，幅度 < 0.5 结束
    if (base_idx > 1) {
      for (i in base_idx:2) {
        if ((df$inflation_rate[i] - df$inflation_rate[i-1]) < -0.5) break
        stage[i-1] <- 0
      }
    }
    # 基准点
    stage[base_idx] <- 1
    
    # 向后搜索：连续下降，幅度 > 0.5 结束
    if (base_idx < n) {
      for (i in (base_idx+1):n) {
        if ((df$inflation_rate[i] - df$inflation_rate[i-1]) > 0.5) break
        stage[i] <- 2
      }
    }
    # 检查每个阶段至少3点
    if (sum(stage == 0, na.rm = TRUE) < 2 | sum(stage != 2, na.rm = TRUE) < 2) return(df[0, ])  # 空 df
    df$stage <- stage
    df
  }) %>%
  ungroup()

# ===============================
# 🔹 去除异常值
# ===============================
# 计算 inflation_rate 的 5% 和 95% 分位数
q_low <- quantile(Lc_stage_final$inflation_rate, 0.001, na.rm = TRUE)
q_high <- quantile(Lc_stage_final$inflation_rate, 0.999, na.rm = TRUE)

# 找出异常 stay_id
outlier_stayid <- Lc_stage_final %>%
  filter(inflation_rate < q_low | inflation_rate > q_high) %>%
  pull(stay_id) %>%
  unique()

# 去除异常 stay_id 的所有记录
Lc_data_clean <- Lc_stage_final %>%
  filter(!stay_id %in% outlier_stayid)
# ===============================
# ===============================

library(tableone)
set_data<- Lc_data_clean %>%
  # 只保留 stage = 0 的行
  filter(stage == 0) %>%
  group_by(stay_id) %>%
  # 每个 stay_id 只取第一行
  slice(1) %>%
  ungroup()

vars = c("gender", "admission_age", "height","weight", "severe_liver_disease", 
         "chronic_pulmonary_disease", "congestive_heart_failure", "diabetes", 
         "renal_disease", "cancer", "charlson_comorbidity_index", "sofa",
         "D7d", "BMI",  "HCT", "net_io", "total_io", "Hb", "Rbc", "Tb", "Alb", "mcv",
         "wbc", "Lac",  "Mchc", "Bili_Hb_ratio", "Ywbc", "Ylac", "inflation_rate")

data <- set_data[vars]
#change object classes
data <- data %>%
  mutate(across(everything(), ~ {
    x <- .
    # 若为 list/data.frame 则先转字符
    if (is.list(x) || is.data.frame(x)) x <- as.character(x)
    # 唯一水平（除 NA）
    nlev <- length(unique(na.omit(x)))
    if (nlev <= 3) factor(x) else x
  }))
# 查看
str(data)

imp_data <-data
dput(names(imp_data))
# 注释说明 vars 中的变量是表 1 中包含的所有协变量
# all covariates in table 1


# 定义数值型（非正态分布）变量列表 catVars
# catVars 中的变量是数值型变量，并且假定它们不服从正态分布
# 在后续的分析中，对于这些非正态分布的数值型变量，可能会采用适合非正态分布数据的统计方法进行处理
catVars <- c(dput(names(imp_data[split(names(imp_data), sapply(imp_data, function(x){ class(x)}))$factor])))

# 定义分类变量列表 nonvar
# nonvar 中的变量是分类变量，例如性别、是否患有某种疾病、是否使用某种药物等
# 对于分类变量，通常会采用不同的统计方法来分析其在不同组之间的分布差异
exactvars <- c("")#假如有T<5变量应使用Fisher精确检验
#nonvar <- c(dput(names(imp_data[split(names(imp_data), sapply(imp_data, function(x){ class(x)}))$numeric]))) # 非正态分布变量
nonvar <-c("HCT", "net_io", "total_io", "Hb", "Rbc", "Tb", 
           "Alb", "mcv", "wbc", "Lac", "Mchc", 
           "Bili_Hb_ratio", "Ywbc", "Ylac", "inflation_rate")


tab_Unmatched<-CreateTableOne(vars = vars, 
                              strata = "D7d",
                              data = imp_data,
                              test = T)
#展示标准化平均差，SMD
print(tab_Unmatched,showAllLevels=TRUE,smd = F)
#查看有无SMD>10%
addmargins(table(ExtractSmd(tab_Unmatched) > 0.1))
#备注：卡方检验p<0.001，SMD>10%。（标准化平均差大于10%，这通常被认为是变量不平衡）
tab_Unmatched1<- print(tab_Unmatched, #构建的table函数（带条件1.2.3）
                       nonnormal = nonvar,#条件4
                       exact = exactvars,#条件5
                       catDigits = 2,contDigits = 2,pDigits = 4, #附加条件
                       smd = TRUE,
                       showAllLevels=TRUE, #显示所有变量
                       quote = FALSE, # 不显示引号
                       noSpaces = TRUE, # #删除用于对齐的空格
                       printToggle = TRUE) #展示输出结果


#write.csv(tab_Unmatched1,'tab_Unmatched1.csv')




