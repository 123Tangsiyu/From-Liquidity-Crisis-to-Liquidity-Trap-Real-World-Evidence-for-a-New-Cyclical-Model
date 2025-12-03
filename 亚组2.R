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
# 只保留 stage = 0，每个 stay_id 取第一行
i_data <- Lc_data_clean %>%
  filter(stage == 0) %>%
  group_by(stay_id) %>%
  slice(1) %>%
  ungroup()

# WBC 分组（这里把阈值分为 <=6 和 >6）
data_age1 <- subset(Lc_data_clean, admission_age <= 60)
data_age2 <- subset(Lc_data_clean, admission_age > 60)

# BMI 分组（注意用普通减号/比较符号）
data_BMI1 <- subset(Lc_data_clean, BMI < 18.5)
data_BMI2 <- subset(Lc_data_clean, BMI >= 18.5 & BMI <= 23.9)
data_BMI3 <- subset(Lc_data_clean, BMI >= 24.0)

# WBC 分组（这里把阈值分为 <=6 和 >6）
data_wbc1 <- subset(Lc_data_clean, wbc <= 6)
data_wbc2 <- subset(Lc_data_clean, wbc > 6)

# Hb 分组（修正原来重复命名与区间写法）
data_hb1 <- subset(Lc_data_clean, Hb > 9)
data_hb2 <- subset(Lc_data_clean, Hb >= 6 & Hb <= 9)
data_hb3 <- subset(Lc_data_clean, Hb < 6)

# Lac（乳酸）分组：注意变量应该是 lactate 或 lac，你原来用了 hb，这里假设字段名为 lac
data_lac1 <- subset(Lc_data_clean, Lac < 2)
data_lac2 <- subset(Lc_data_clean, Lac >= 2 & Lac <= 4)
data_lac3 <- subset(Lc_data_clean, Lac > 4)

# 举例：把 data_set 定为 i_data（如果你想用 stage==0 的子集作为分析基础）
data_set <- data_lac3

# 最后根据 data_set 的 stay_id 筛 math_data
math_data <- Lc_data_clean %>%
  filter(stay_id %in% data_set$stay_id)


# =====================================================================
# 📦 载入必要包
# =====================================================================
library(mgcv)
library(tidyverse)
library(gghalves)
library(ggsignif)
library(patchwork)
library(rstatix)

set_data <-Lc_data_clean %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id, stage) %>%
  mutate(row_id = row_number()) %>%
  filter(
    (stage == 0 & row_id == 1) |
      (MARK_last7d == 1)
  ) %>%
  filter(!is.na(stage)) %>%  # 只保留point非空的行
  ungroup() %>%
  select(-row_id)


# =====================================================================
# 🔹 绘图函数封装（复用）
# =====================================================================
plot_halfbox_gam <- function(df, yvar, ylabel, title, ylimit, y_pos, panel_tag){
  
  # 🔹 定义比较组
  comparisons <- list(c("0", "1"))
  
  # 🔹 对每个 D7d 独立拟合 GAM
  pred_list <- df %>%
    group_by(D7d) %>%
    group_modify(~{
      gam_fit <- mgcv::gam(as.formula(paste(yvar, "~ point_num")), data = .x)
      newdata <- data.frame(point_num = c(0, 1))
      pred <- predict(gam_fit, newdata = newdata, se.fit = TRUE)
      tibble(D7d = unique(.x$D7d),
             point_num = newdata$point_num,
             fit = pred$fit,
             se.fit = pred$se.fit)
    }) %>%
    ungroup()
  
  
  
  # 🔹 绘图
  p <- ggplot(df, aes(x = factor(point_num), y = !!sym(yvar), fill = factor(point_num))) +
    gghalves::geom_half_violin(side = "l", alpha = 0.6, color = "transparent", trim = TRUE, adjust = 0.4) +
    gghalves::geom_half_boxplot(side = "r", errorbar.length = 0.5, width = 0.3,
                                outlier.shape = NA, alpha = 0.7, color = "black") +
    geom_signif(
      comparisons = comparisons, test = "t.test", test.args = list(paired = FALSE),
      map_signif_level = TRUE, y_position = y_pos, tip_length = 0.001, textsize = 4, vjust = 0.5
    ) +
    geom_line(data = pred_list, aes(x = factor(point_num), y = fit, group = 1), 
              color = "#6C60AB", linewidth = 1.2, na.rm = TRUE) +  # `na.rm = TRUE` 忽略NA
    geom_ribbon(data = pred_list, aes(x = factor(point_num), ymin = fit - 1.96 * se.fit, ymax = fit + 1.96 * se.fit),
                fill = "#6C60AB", alpha = 0.15, inherit.aes = FALSE) +
    coord_cartesian(ylim = ylimit) +
    theme_classic(base_size = 14) +
    theme(
      aspect.ratio = 2,
      axis.line = element_line(colour = "black"),
      #axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
      axis.text.y = element_text(angle = 45, vjust = 1, hjust = 1),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      legend.position = "none"
    ) +
    facet_wrap(~ D7d, scales = "free_x", drop = TRUE) + # 删除空面板
    labs(x = "", y = ylabel) +
    ggtitle(panel_tag) +
    scale_fill_manual(values = c("0" = "#508AC7", "1" = "#D93F49")) +
    scale_color_manual(values = c("0" = "#508AC7", "1" = "#D93F49"))
  
  return(p)
} 


# =====================================================================
# 🔹 数据分组并绘图
# =====================================================================

make_plot_set <- function(tags) {
  data <- set_data %>%
    arrange(stay_id, time1) %>%
    mutate(point = case_when(
      stage == 0 ~ "0",
      MARK_last7d == 1 ~ "1"
    )) %>%
    filter(!is.na(point)) %>%  # 只保留point非空的行
    group_by(stay_id) %>%
    ungroup() %>%
    mutate(
      point_num = as.numeric(point)
    )
  
  p1 <- plot_halfbox_gam(data, "inflation_rate", "Inflation Rate", "inflation_rate", c(0, 7), c(6), tags[1])
  p2 <- plot_halfbox_gam(data, "Bili_Hb_ratio", "HTR", "Bili_Hb_ratio", c(0, 2.3), c(2), tags[2])
  return(list(p1, p2))
}
# =====================================================================
# 🔹 生成四张图
# =====================================================================
plots_D0 <- make_plot_set(c("(A1)","(A2)"))

# 拼接展示
final_plot1 <-  plots_D0[[1]] + plots_D0[[2]]
final_plot1

# =====================================================================
# 🔹 生成统计表格
# =====================================================================
library(rstatix)
# 将两组数据合并后统一计算
data_all <- set_data %>%
  arrange(stay_id, time1) %>%
  mutate(point = case_when(
    stage == 0 ~ "0",
    MARK_last7d == 1 ~ "1"
  )) %>%
  filter(!is.na(point)) %>%  # 只保留point非空的行
  group_by(stay_id) %>%
  ungroup() %>%
  mutate(
    point_num = as.numeric(point)
  )

# ===============================
# 3️⃣ 进行组间统计检验（非配对）
# ===============================
# 对 inflation_rate
stat_inflation <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(inflation_rate ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()

stat_Bili_Hb <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(Bili_Hb_ratio ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()


# 合并所有检验结果
stat_all <- bind_rows(
  stat_inflation,
  stat_Bili_Hb
)

stat_all
# ===============================
# 2️⃣ 生成统计汇总表
# ===============================

stats_table <- data_all %>%
  group_by(D7d, point_num) %>%
  summarise(
    n = n(),
    # Bili_Hb_ratio
    median_Bili_Hb = median(Bili_Hb_ratio, na.rm = TRUE),
    IQR_Bili_Hb = IQR(Bili_Hb_ratio, na.rm = TRUE),
    
    # inflation_rate
    median_inflation = median(inflation_rate, na.rm = TRUE),
    IQR_inflation = IQR(inflation_rate, na.rm = TRUE),
    
    .groups = "drop"
  )

# ===============================
# 统计表 pivot 长格式
# ===============================
stats_long <- stats_table %>%
  pivot_longer(
    cols = -c(D7d, point_num, n),
    names_to = c("stat", "variable"),
    names_pattern = "(mean|sd|median|IQR)_(.*)"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)



#write.csv(stat_all,'pstat_all_lac3.csv')
#write.csv(stats_long,'pstats_long_lac3.csv')










# ===============================
# ===============================
library(mgcv)
library(ggplot2)
library(dplyr)
library(patchwork)

# ===============================
# 第一个图表：双Y轴时间序列
# ===============================

# 准备所有阶段的数据
data_all_stages <- math_data %>%
  filter(D7d == 1) %>%
  filter(!is.na(stage)) %>%
  arrange(stay_id, time1) %>%
  ungroup()

# 使用普通gam模型（不包含随机效应）
gamm_bili_all <- gam(
  Bili_Hb_ratio ~ s(time1, k = 3), 
  data = data_all_stages
)

gamm_inflation_all <- gam(
  inflation_rate ~ s(time1, k = 5), 
  data = data_all_stages
)

# 生成预测数据
time_range <- range(data_all_stages$time1, na.rm = TRUE)
time_seq <- seq(time_range[1], time_range[2], length = 200)

# 为模型1生成预测数据
gamm_bili_pred <- as.data.frame(
  predict(gamm_bili_all, 
          data.frame(time1 = time_seq), 
          se.fit = TRUE))

gamm_bili_pred$time1 <- time_seq
gamm_bili_pred$variable <- "Bili_Hb_ratio"

# 为模型2生成预测数据
gamm_inflation_pred <- as.data.frame(
  predict(gamm_inflation_all, 
          data.frame(time1 = time_seq), 
          se.fit = TRUE))

gamm_inflation_pred$time1 <- time_seq
gamm_inflation_pred$variable <- "inflation_rate"

# 合并预测数据
pred_all <- rbind(gamm_bili_pred, gamm_inflation_pred)

# 标准化两个变量的范围
max_bili <- max(pred_all$fit[pred_all$variable == "Bili_Hb_ratio"], na.rm = TRUE)
max_inflation <- max(pred_all$fit[pred_all$variable == "inflation_rate"], na.rm = TRUE)
scale_factor <- max_bili / max_inflation

# 创建双Y轴图
combined_plot0 <- ggplot() +
  # Bili_Hb_ratio 拟合线和置信区间
  geom_line(
    data = pred_all %>% filter(variable == "Bili_Hb_ratio"),
    aes(x = time1, y = fit, color = "Bili/Hb Ratio"),
    size = 1.2
  ) +
  geom_ribbon(
    data = pred_all %>% filter(variable == "Bili_Hb_ratio"),
    aes(x = time1,
        ymin = fit - 1.96 * se.fit,
        ymax = fit + 1.96 * se.fit,
        fill = "Bili/Hb Ratio"),
    alpha = 0.15
  ) +
  # inflation_rate 拟合线和置信区间 (缩放)
  geom_line(
    data = pred_all %>% filter(variable == "inflation_rate"),
    aes(x = time1, y = fit * scale_factor, color = "Inflation Rate"),
    size = 1.2
  ) +
  geom_ribbon(
    data = pred_all %>% filter(variable == "inflation_rate"),
    aes(x = time1,
        ymin = (fit - 1.96 * se.fit) * scale_factor,
        ymax = (fit + 1.96 * se.fit) * scale_factor,
        fill = "Inflation Rate"),
    alpha = 0.15
  ) +
  theme_classic(base_size = 12) +
  scale_color_manual(
    name = "",
    values = c("Bili/Hb Ratio" = "#2E86AB", 
               "Inflation Rate" = "#A23B72")
  ) +
  scale_fill_manual(
    name = "",
    values = c("Bili/Hb Ratio" = "#2E86AB",
               "Inflation Rate" = "#A23B72")
  ) +
  scale_y_continuous(
    name = "HTR",
    sec.axis = sec_axis(~./scale_factor, name = "Inflation Rate")
  ) +
  labs(
    x = "Time (hours)",
    title = "A: Temporal Trajectories"
  ) +
  theme(
    aspect.ratio = 0.75,
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle = element_text(size = 10, hjust = 0),
    legend.position = c(0.5, 0.25),
    legend.title = element_blank(),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.3), color = NA)
  ) 

# ===============================
# 第二个图表：阶段分组关系图
# ===============================

# 准备阶段0&1的数据
data_stage01 <- math_data %>%
  filter(D7d == 1) %>%
  filter(!is.na(stage)) %>%
  filter(stage %in% c(0, 1)) %>%
  arrange(stay_id, time1) %>%
  ungroup()

# 准备阶段1&2的数据
data_stage12 <- math_data %>%
  filter(D7d == 1) %>%
  filter(!is.na(stage)) %>%
  filter(stage %in% c(1, 2)) %>%
  arrange(stay_id, time1) %>%
  ungroup()

# 使用普通gam模型拟合阶段0&1
gam_stage01 <- gam(
  Bili_Hb_ratio ~ s(inflation_rate, k = 3), 
  data = data_stage01
)


# 使用普通gam模型拟合阶段1&2
gam_stage12 <- gam(
  Bili_Hb_ratio ~ s(inflation_rate, k = 3), 
  data = data_stage12
)


# 生成预测数据
inflation_range01 <- range(data_stage01$inflation_rate, na.rm = TRUE)
inflation_seq01 <- seq(inflation_range01[1], inflation_range01[2], length = 200)

pred_stage01 <- as.data.frame(
  predict(gam_stage01, 
          data.frame(inflation_rate = inflation_seq01), 
          se.fit = TRUE))

pred_stage01$inflation_rate <- inflation_seq01
pred_stage01$group <- "Stage 0 & 1"

# 生成预测数据
inflation_range12 <- range(data_stage12$inflation_rate, na.rm = TRUE)
inflation_seq12 <- seq(inflation_range12[1], inflation_range12[2], length = 200)

pred_stage12 <- as.data.frame(
  predict(gam_stage12, 
          data.frame(inflation_rate = inflation_seq12), 
          se.fit = TRUE))

pred_stage12$inflation_rate <- inflation_seq12
pred_stage12$group <- "Stage 1 & 2"

# 合并预测数据
pred_all_stages <- rbind(pred_stage01, pred_stage12)

# 创建关系图
combined_plot1 <- ggplot() +
  # 阶段0&1 拟合线和置信区间
  geom_line(
    data = pred_all_stages %>% filter(group == "Stage 0 & 1"),
    aes(x = inflation_rate, y = fit, color = "Stage 0 & 1"),
    size = 1.2
  ) +
  geom_ribbon(
    data = pred_all_stages %>% filter(group == "Stage 0 & 1"),
    aes(x = inflation_rate,
        ymin = fit - 1.96 * se.fit,
        ymax = fit + 1.96 * se.fit,
        fill = "Stage 0 & 1"),
    alpha = 0.15
  ) +
  
  # 阶段1&2 拟合线和置信区间
  geom_line(
    data = pred_all_stages %>% filter(group == "Stage 1 & 2"),
    aes(x = inflation_rate, y = fit, color = "Stage 1 & 2"),
    size = 1.2
  ) +
  geom_ribbon(
    data = pred_all_stages %>% filter(group == "Stage 1 & 2"),
    aes(x = inflation_rate,
        ymin = fit - 1.96 * se.fit,
        ymax = fit + 1.96 * se.fit,
        fill = "Stage 1 & 2"),
    alpha = 0.15
  ) +
  
  theme_classic(base_size = 12) +
  scale_color_manual(
    name = "",
    values = c("Stage 0 & 1" = "#2E86AB", 
               "Stage 1 & 2" = "#A23B72")
  ) +
  scale_fill_manual(
    name = "",
    values = c("Stage 0 & 1" = "#2E86AB",
               "Stage 1 & 2" = "#A23B72")
  ) +
  labs(
    x = "Inflation Rate",
    y = "HTR",
    title = "(B) Inflation Rate - HTR Loop"
  ) +
  coord_cartesian(xlim = c(1, 5),ylim = c(-0.1, 1.2))+
  theme(
    aspect.ratio = 1,
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle = element_text(size = 10, hjust = 0),
    legend.position = "none"
  )

# ===============================
# 合并图表
# ===============================

# 使用patchwork包合并图表
final_plot1 <- combined_plot0 + combined_plot1 +
  plot_annotation(
    title = "Non-Survived Patients",
    theme = theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5)
    )
  ) 

# 显示最终图表
print(final_plot1)


#write.csv(stat_all,'pstat_all_bmi3.csv')
#write.csv(stats_long,'pstats_long_bmi3.csv')





