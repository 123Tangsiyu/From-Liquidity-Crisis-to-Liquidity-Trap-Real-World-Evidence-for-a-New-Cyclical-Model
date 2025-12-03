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
  select(stay_id, admit_time, check_time,first_rbc_time, LAST_DAY, HCT, net_io, total_io,
         Hb, Rbc, Tb, Alb, Osm, neutrophil, lymphocyte, mcv, mchc, Pla, wbc, Lac) %>%
  mutate(
    admit_time = as.POSIXct(admit_time, format = "%Y/%m/%d %H:%M"),
    check_time = as.POSIXct(check_time, format = "%Y/%m/%d %H:%M"),
    LAST_DAY   = as.POSIXct(LAST_DAY, format = "%Y/%m/%d %H:%M"),
    time1 = as.numeric(difftime(check_time, admit_time, units = "hours")),
    time2 = as.numeric(difftime(LAST_DAY, check_time, units = "hours")),
    time3 = as.numeric(difftime(LAST_DAY, admit_time, units = "hours")),
    time4 = as.numeric(difftime(first_rbc_time, admit_time, units = "hours")),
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
  filter(time1 <= 8*24) %>%
  mutate(
    # 计算 net_io 变化量，首个时间点直接取 net_io 值
    net_io_diff = if_else(row_number() == 1,
                          net_io,
                          net_io - lag(net_io)),
    
    # net_io 最大值及其时间点
    net_io_max = max(net_io, na.rm = TRUE),
    net_io_max_time = time1[which.max(net_io)],
    
    # ==== 标记关键时间点 ====
    MARK_first = if_else(row_number() == 1, 1, 0),
    MARK_last7d = if_else(row_number() == max(row_number(), na.rm = TRUE), 1, 0)
  ) %>%
  filter(any(net_io/weight > 1000*0.1, na.rm = TRUE) ) %>%
  filter(dplyr::n() >= 3) %>%
  ungroup()

# ===============================
# 🔹 定义阶段 stage（基于 inflation_rate 最大的有效点）
# ===============================

Lc_stage_final <- Lc_data %>%
  arrange(stay_id, time1) %>%
  group_by(stay_id) %>%
  mutate(io_ratio = net_io / weight,
         valid_point = io_ratio > 1000 * 0.1) %>%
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


# 简洁写法
data_all <- Lc_data_clean %>%
  filter(time4 >= time1 & time1 < 7*24) %>%      # 时间条件
  group_by(stay_id) %>%                           # 以患者分组
  filter(n() >= 3) %>%                            # 每个患者至少 3 个点
  ungroup()

first_rows <- data_all %>%
  group_by(stay_id) %>%
  slice(1) %>%        # 每组取第 1 行
  ungroup()


#data_x1_in_all<-subset(first_rows,Alb>=30)
#data_x2_in_all<-subset(first_rows,Alb<30)

#data_x1_in_all<-subset(first_rows,sofa>=5)
#data_x2_in_all<-subset(first_rows,sofa<5)

#data_x1_in_all<-subset(first_rows,wbc>=10)
#data_x2_in_all<-subset(first_rows,wbc<10)

data_x1_in_all<-subset(first_rows,Hb>=9)
data_x2_in_all<-subset(first_rows,Hb<9)

data_x1 <-  data_all[data_all$stay_id %in% data_x1_in_all$stay_id, ]
data_x2 <- data_all[data_all$stay_id %in% data_x2_in_all$stay_id, ]


# =====================================================================
# 📦 载入必要包
# =====================================================================

library(mgcv)        # 广义加性模型 (GAM) 的主要包
library(gamm4)       # GAMM 模型实现
library(gratia)      # 用于 GAM 结果的可视化
library(splines)     # 样条平滑
library(tidyverse)   # 数据处理与可视化
library(patchwork)   # 多个图的拼接\

#模型预测
gamm_pbmas_ms11 <- gamm4(
  inflation_rate ~ s(net_io, k = 4), 
  random = ~(ns(1+net_io, df = 2)|id), 
  data = data_x1
);gamm_pbmas_ms11

gamm_pbmas_ms12 <- gamm4(
  inflation_rate ~ s(net_io, k = 4), 
  random = ~(ns(1+net_io, df = 2)|id), 
  data = data_x2
);gamm_pbmas_ms12

# 生成预测数据
generate_prediction_data <- function(model, data, n_points = 200) {
  net_io_seq <- seq(min(data$net_io), max(data$net_io), length = n_points)
  pred <- predict(model$gam, data.frame(net_io = net_io_seq), se.fit = TRUE)
  result <- as.data.frame(pred)
  result$net_io <- net_io_seq
  return(result)
}

gamm_pbmas_11 <- generate_prediction_data(gamm_pbmas_ms11, data_x2)
gamm_pbmas_12 <- generate_prediction_data(gamm_pbmas_ms12, data_x2)

# 计算导数
gamm_pbmas_m_d1 <- derivatives(gamm_pbmas_ms11$gam, order = 1, type = "central")
gamm_pbmas_m_d2 <- derivatives(gamm_pbmas_ms12$gam, order = 1, type = "central")

# 主图表：GAMM拟合曲线
main_plot <- ggplot() +
  # 数据系列1
  geom_ribbon(data = gamm_pbmas_11, 
              aes(x = net_io, y = fit, 
                  ymin = fit - (1.96 * se.fit), 
                  ymax = fit + (1.96 * se.fit)),
              alpha = 0.2, fill = "#2E86AB") +
  geom_line(data = gamm_pbmas_11, 
            aes(x = net_io, y = fit, color = "High Hb (≥9)"), 
            linewidth = 1) +
  # 数据系列2
  geom_ribbon(data = gamm_pbmas_12, 
              aes(x = net_io, y = fit, 
                  ymin = fit - (1.96 * se.fit), 
                  ymax = fit + (1.96 * se.fit)),
              alpha = 0.2, fill = "#A23B72") +
  geom_line(data = gamm_pbmas_12, 
            aes(x = net_io, y = fit, color = "Low Hb (<9)"), 
            linewidth = 1) +
  scale_color_manual(values = c("High Hb (≥9)" = "#2E86AB", 
                                "Low Hb (<9)" = "#A23B72")) +
  theme_classic() +
  labs(x = "Fluid Balance (mL)", 
       y = "Inflation Rate", 
       color = "SOFA Group",
       title = "(A) GAMM") +
  theme(legend.position = c(0.2, 0.8),
        legend.background = element_rect(fill = "white", colour = "black"))

# 导数图表
derivative_plot <- ggplot() +
  geom_line(data = gamm_pbmas_m_d1, 
            aes(x = net_io, y = .derivative, color = "High SOFA (≥5)"),
            linewidth = 1) +
  geom_line(data = gamm_pbmas_m_d2, 
            aes(x = net_io, y = .derivative, color = "Low SOFA (<5)"), 
            linewidth = 1) +
  scale_color_manual(values = c("High SOFA (≥5)" = "#2E86AB", 
                                "Low SOFA (<5)" = "#A23B72")) +
  theme_classic() +
  labs(x = "Fluid Balance (mL)", 
       y = "Inflation Rate Velocity", 
       color = "SOFA Group",
       title = "(B) Estimated Inflation Rate Velocity") +
  theme(legend.position = "none")

# 组合图表
combined_plot <- main_plot / derivative_plot + 
  plot_layout(heights = c(2, 0.5))

# 显示组合图表
print(combined_plot)
