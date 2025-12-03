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

# =====================================================================
# =====================================================================
library(MatchIt)
library(tableone)

# 首先提取每个阶段的关键记录
# 提取每个阶段的关键记录，并确保关键变量不为空
mathdata_clean <- Lc_data_clean %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id, stage) %>%
  mutate(row_id = row_number()) %>%
  filter(
    (stage == 0 & row_id == 1) |      # 阶段0取第一条记录
      (stage == 1 & row_id == 1) |    # 阶段1取第一条记录
      (stage == 2 & row_id == n()) |  # 阶段2取最后一条记录
      (MARK_last7d == 1)              # 包含MARK_last7d == 1的记录
  ) %>%
  ungroup() %>%
  select(-row_id) %>%
  # 检查选中的这些行中关键变量是否为空
  filter(
    !is.na(inflation_rate) &
      !is.na(Bili_Hb_ratio) &
      !is.na(total_io) &
      !is.na(Mchc) &
      !is.na(Ywbc) &
      !is.na(Ylac)
  ) %>%
  # 确保每个患者在三个阶段都有记录，并且有MARK_first和MARK_last7d的记录
  group_by(stay_id) %>%
  filter(
    n_distinct(stage) == 3,  # 确保有三个阶段的记录
    any(MARK_last7d == 1)    # 确保有MARK_last7d == 1的记录
  ) %>%
  ungroup()


i_data <- mathdata_clean %>%
  # 只保留 stage = 0 的行
  filter(stage == 0) %>%
  group_by(stay_id) %>%
  # 每个 stay_id 只取第一行
  slice(1) %>%
  ungroup()

set.seed(123)
# 1️⃣ 计算倾向得分
# 直接用公式一次性做倾向得分与匹配
m.out<-NULL
m.out <- matchit(
  D7d ~ admission_age +weight +Bili_Hb_ratio+inflation_rate+
    chronic_pulmonary_disease+admission_age+severe_liver_disease+
    gender+diabetes+Ylac+total_io+Rbc+sofa,
  data = i_data,
  method = "nearest",   # 最近邻
  ratio = 1,            # 1:1
  caliper = 0.5,         # 卡钳
)

# 查看匹配摘要和平衡性
summary(m.out)

# 提取匹配后的数据
matched_data<-NULL
matched_data <- match.data(
  m.out,
  distance = "pscore",     # 倾向评分列名
  weights  = "match_wt",   # 匹配权重列名
  subclass = "match_sub"   # 匹配组编号列名
)


vars = c("gender", "admission_age", "height","weight", "severe_liver_disease", 
         "chronic_pulmonary_disease", "congestive_heart_failure", "diabetes", 
         "renal_disease", "cancer", "charlson_comorbidity_index", "sofa",
         "D7d", "BMI",  "HCT", "net_io", "total_io", "Hb", "Rbc", "Tb", "Alb", "mcv",
         "wbc", "Lac",  "Mchc", "Bili_Hb_ratio", "Ywbc", "Ylac", "inflation_rate")


data <- matched_data[vars]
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



catVars <- c(dput(names(imp_data[split(names(imp_data), sapply(imp_data, function(x){ class(x)}))$factor])))

exactvarsc <- c("")#假如有T<5变量应使用Fisher精确检验
nonvar <- c(dput(names(imp_data[split(names(imp_data), sapply(imp_data, function(x){ class(x)}))$numeric]))) # 非正态分布变量

tab_Unmatched<-CreateTableOne(vars = vars, 
                              strata = "D7d",
                              data = imp_data,
                              test = T)

#展示标准化平均差，SMD
print(tab_Unmatched,showAllLevels=TRUE,smd = TRUE)
#查看有无SMD>10%
addmargins(table(ExtractSmd(tab_Unmatched) > 0.1))
#备注：卡方检验p<0.001，SMD>10%。（标准化平均差大于10%，这通常被认为是变量不平衡）
tab_Unmatched1<- print(tab_Unmatched, #构建的table函数（带条件1.2.3）
                       nonnormal = nonvar,#条件4
                       #exact = exactvars,#条件5
                       catDigits = 2,contDigits = 2,pDigits = 4, #附加条件
                       smd = TRUE,
                       showAllLevels=TRUE, #显示所有变量
                       quote = FALSE, # 不显示引号
                       noSpaces = TRUE, # #删除用于对齐的空格
                       printToggle = TRUE) #展示输出结果

math_data <- Lc_data_clean %>%
  filter(stay_id %in% imp_data$stay_id)

#write.csv(tab_Unmatched1,'tabp1.csv')
# =====================================================================
# 📦 载入必要包
# =====================================================================
library(mgcv)
library(tidyverse)
library(gghalves)
library(ggsignif)
library(patchwork)


# =====================================================================
# 🔹 绘图函数封装（复用）
# =====================================================================
plot_halfbox_gam <- function(df, yvar, ylabel, title, ylimit, y_pos, panel_tag) {
  
  # 🔹 定义比较组
  comparisons <- list(c("0", "1"), c("0", "2"), c("1", "2"))
  
  # 🔹 对每个 D7d 独立拟合 GAM  
  pred_list <- df %>%
    group_by(D7d) %>%
    group_modify(~{
      gam_fit <- mgcv::gam(as.formula(paste(yvar, "~ s(stage, k = 3)")), data = .x)
      newdata <- data.frame(stage = seq(min(.x$stage), max(.x$stage), length.out = 200))
      pred <- predict(gam_fit, newdata = newdata, se.fit = TRUE)
      tibble(D7d = unique(.x$D7d),
             stage = newdata$stage,
             fit = pred$fit,
             se.fit = pred$se.fit)
    }) %>%
    ungroup()
  
  # 🔹 绘图
  p <- ggplot(df, aes(x = factor(stage), y = !!sym(yvar), fill = factor(stage))) +
    gghalves::geom_half_violin(side = "l", alpha = 0.6, color = "transparent", trim = TRUE, adjust = 0.4) +
    gghalves::geom_half_boxplot(side = "r", errorbar.length = 0.5, width = 0.3,
                                outlier.shape = NA, alpha = 0.7, color = "black") +
    geom_signif(
      comparisons = comparisons, test = "t.test", test.args = list(paired = FALSE),
      map_signif_level = TRUE, y_position = y_pos, tip_length = 0.001, textsize = 4, vjust = 0.5
    ) +
    geom_line(data = pred_list, aes(x = stage+1, y = fit), color = "#6C60AB", linewidth = 1, inherit.aes = FALSE) +
    geom_ribbon(data = pred_list, aes(x = stage+1, ymin = fit - 1.96 * se.fit, ymax = fit + 1.96 * se.fit),
                fill = "#6C60AB", alpha = 0.15, inherit.aes = FALSE) +
    coord_cartesian(ylim = ylimit) +
    theme_classic(base_size = 14) +
    theme(
      aspect.ratio = 2,
      axis.line = element_line(colour = "black"),
      axis.text.y = element_text(angle = 45, vjust = 1, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    ) +
    facet_wrap(~ D7d, scales = "free_x") +
    labs(x = "", y = ylabel) +
    ggtitle(panel_tag) +
    scale_fill_manual(values = c("0" = "#508AC7", "1" = "#EFC729", "2" = "#D93F49")) +
    scale_color_manual(values = c("0" = "#508AC7", "1" = "#EFC729", "2" = "#D93F49"))
  
  return(p)
} 

# =====================================================================
# 🔹 数据分组并绘图
# =====================================================================

make_plot_set <- function(tags) {
  data <- math_data %>%
    filter(!is.na(stage), stage %in% c(0, 1, 2)) %>%
    arrange(stay_id, time1) %>%
    group_by(stay_id, stage) %>%
    mutate(row_id = row_number()) %>%
    filter(
      (stage == 0 & row_id == 1) |
        (stage == 1 & row_id == 1) |
        (stage == 2 & row_id == n())
    ) %>%
    filter(!is.na(stage)) %>%  # 只保留point非空的行
    ungroup() %>%
    select(-row_id)
  
  p1 <- plot_halfbox_gam(data, "net_io", "Fluid balance", "net_io", c(-7000, 12500), c(9000, 11000, 10000), tags[1])
  p2 <- plot_halfbox_gam(data, "inflation_rate", "Inflation Rate", "inflation_rate", c(0.5, 7.5), c(6, 7, 6.5), tags[2])
  p3 <- plot_halfbox_gam(data, "Bili_Hb_ratio", "HTR", "Bili_Hb_ratio", c(0, 1.6), c(1, 1.2, 1.1), tags[3])
  
  p4 <- plot_halfbox_gam(data, "Ywbc", "Ywbc", "Ywbc", c(0, 15), c(11, 13, 12), tags[4])
  p5 <- plot_halfbox_gam(data, "Mchc", "Mchc", "Mchc", c(28, 40),  c(36, 38, 37), tags[5])
  p6 <- plot_halfbox_gam(data, "Ylac", "Ylac", "Ylac", c(0, 6), c(4, 5, 4.5), tags[6])
  
  return(list(p1, p2, p3,p4, p5, p6))
}
# =====================================================================
# 🔹 生成四张图
# =====================================================================
plots_D0 <- make_plot_set(c("(A1)","(A2)", "(A3)","(A4)","(A5)", "(A6)"))

# 拼接展示
final_plot1 <-  plots_D0[[1]] + plots_D0[[2]] + plots_D0[[3]] +
  plots_D0[[4]] + plots_D0[[5]] + plots_D0[[6]] 
final_plot1

# =====================================================================
# 🔹 生成统计表格
# =====================================================================
library(rstatix)
# 将两组数据合并后统一计算
data_all <- math_data %>%
  filter( !is.na(stage), stage %in% c(0, 1, 2)) %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id, stage) %>%
  mutate(row_id = row_number()) %>%
  filter(
    (stage == 0 & row_id == 1) |
      (stage == 1 & row_id == 1) |
      (stage == 2 & row_id == n())
  ) %>%
  filter(!is.na(stage)) %>%  # 只保留point非空的行
  ungroup() %>%
  select(-row_id)



# ===============================
# 3️⃣ 进行组间统计检验（非配对）
# ===============================
# 使用函数简化代码
perform_comparisons <- function(data, var_name) {
  # 同一D7d组内不同stage之间的比较
  within_comparison <- data %>%
    group_by(D7d) %>%
    pairwise_wilcox_test(as.formula(paste(var_name, "~ stage")), 
                         paired = FALSE, p.adjust.method = "bonferroni") %>%
    ungroup() %>%
    mutate(comparison_type = "within_D7d")
  
  # 同一stage下不同D7d组之间的比较
  between_comparison <- data %>%
    group_by(stage) %>%
    pairwise_wilcox_test(as.formula(paste(var_name, "~ D7d")), 
                         paired = FALSE, p.adjust.method = "bonferroni") %>%
    ungroup() %>%
    mutate(comparison_type = "between_D7d")
  
  # 合并结果并添加变量名
  bind_rows(within_comparison, between_comparison) %>%
    mutate(variable = var_name) %>%
    select(variable, comparison_type, everything())
}

# 对所有变量执行比较
variables <- c("inflation_rate", "Bili_Hb_ratio", "net_io", "Mchc", "Ywbc", "Ylac")
stat_all <- map_dfr(variables, ~perform_comparisons(data_all, .x))

stat_all
# ===============================
# 2️⃣ 生成统计汇总表
# ===============================

stats_table <- data_all %>%
  group_by(D7d, stage) %>%
  summarise(
    n = n(),
    
    # Bili_Hb_ratio
    mean_Bili_Hb = mean(Bili_Hb_ratio, na.rm = TRUE),
    sd_Bili_Hb = sd(Bili_Hb_ratio, na.rm = TRUE),
    median_Bili_Hb = median(Bili_Hb_ratio, na.rm = TRUE),
    IQR_Bili_Hb = IQR(Bili_Hb_ratio, na.rm = TRUE),
    
    # inflation_rate
    mean_inflation = mean(inflation_rate, na.rm = TRUE),
    sd_inflation = sd(inflation_rate, na.rm = TRUE),
    median_inflation = median(inflation_rate, na.rm = TRUE),
    IQR_inflation = IQR(inflation_rate, na.rm = TRUE),
    
    # net_io
    mean_net_io = mean(net_io, na.rm = TRUE),
    sd_net_io = sd(net_io, na.rm = TRUE),
    median_net_io = median(net_io, na.rm = TRUE),
    IQR_net_io = IQR(net_io, na.rm = TRUE),
    
    # Mchc
    mean_Mchc = mean(Mchc, na.rm = TRUE),
    sd_Mchc = sd(Mchc, na.rm = TRUE),
    median_Mchc = median(Mchc, na.rm = TRUE),
    IQR_Mchc = IQR(Mchc, na.rm = TRUE),
    
    # Ywbc
    mean_Ywbc = mean(Ywbc, na.rm = TRUE),
    sd_Ywbc = sd(Ywbc, na.rm = TRUE),
    median_Ywbc = median(Ywbc, na.rm = TRUE),
    IQR_Ywbc = IQR(Ywbc, na.rm = TRUE),
    
    # Ylac
    mean_Ylac = mean(Ylac, na.rm = TRUE),
    sd_Ylac = sd(Ylac, na.rm = TRUE),
    median_Ylac = median(Ylac, na.rm = TRUE),
    IQR_Ylac = IQR(Ylac, na.rm = TRUE),
    
    .groups = "drop"
  )

# ===============================
# 统计表 pivot 长格式
# ===============================
stats_long <- stats_table %>%
  pivot_longer(
    cols = -c(D7d, stage, n),
    names_to = c("stat", "variable"),
    names_pattern = "(mean|sd|median|IQR)_(.*)"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)


#write.csv(stats_long,'stats_long1p.csv')
#write.csv(stat_all,'stat_all1p.csv')