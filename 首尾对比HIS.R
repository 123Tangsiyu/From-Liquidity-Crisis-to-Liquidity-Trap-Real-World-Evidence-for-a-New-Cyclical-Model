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
# 🔹 首尾变化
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
  data <-  set_data %>%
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
  
  # 生成六张图，分别传入不同的标签
  p1 <- plot_halfbox_gam(data, "net_io", "Fluid balance", "net_io", c(-8000, 11000), c(9000), tags[1])
  p2 <- plot_halfbox_gam(data, "inflation_rate", "Inflation Rate", "inflation_rate", c(0, 9), c(8), tags[2])
  p3 <- plot_halfbox_gam(data, "Bili_Hb_ratio", "HTR", "Bili_Hb_ratio", c(0, 1.8), c(1.2, 1.4, 1.3), tags[3])
  
  p4 <- plot_halfbox_gam(data, "Ywbc", "Ywbc", "Ywbc", c(0, 18), c(15), tags[4])
  p5 <- plot_halfbox_gam(data, "Mchc", "Mchc", "Mchc", c(28, 42),  c(37, 39, 38), tags[5])
  p6 <- plot_halfbox_gam(data, "Ylac", "Ylac", "Ylac", c(0, 10), c(8), tags[6])
  
  return(list(p1, p2, p3, p4, p5, p6))
}

# =====================================================================
# 🔹 生成四张图
# =====================================================================
plots_D0 <- make_plot_set(c("(B1)","(B2)", "(B3)","(B4)","(B5)", "(B6)"))

# 拼接展示
final_plot1 <-  plots_D0[[1]] + plots_D0[[2]] + plots_D0[[3]] +plots_D0[[4]] + plots_D0[[5]] + plots_D0[[6]] 

final_plot1

# =====================================================================
# 🔹 生成统计表格
# =====================================================================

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

stat_net_io <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(net_io ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()

stat_Mchc <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(Mchc ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()

stat_Ywbc <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(Ywbc ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()

stat_Ylac <- data_all %>%
  group_by(D7d) %>%
  pairwise_wilcox_test(Ylac ~ point_num, paired = FALSE, p.adjust.method = "bonferroni") %>%
  ungroup()

# 合并所有检验结果
stat_all <- bind_rows(
  stat_inflation,
  stat_Bili_Hb,
  stat_net_io,
  stat_Mchc,
  stat_Ywbc,
  stat_Ylac
)

stat_all
#write.csv(stat_all,'stat_all2.csv')
# ===============================
# 2️⃣ 生成统计汇总表
# ===============================

stats_table <- data_all %>%
  group_by(D7d, point_num) %>%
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
    cols = -c(D7d, point_num, n),
    names_to = c("stat", "variable"),
    names_pattern = "(mean|sd|median|IQR)_(.*)"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)
#write.csv(stats_long,'stats_long2.csv')







