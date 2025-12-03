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

trend_patients <- Lc_data_clean %>%
  #filter(D7d == 0) %>%
  filter(D7d == 0) %>%
  distinct(stay_id) %>%
  pull(stay_id)
trend_patients

#M637627042937558937
#M637624613846641014
#M637631668020250951
#M638384862034832506
target_id <- "M637624613846641014"   # ← 改成你要画的 stay_id


#
#filter(D7d == 1) %>%

#M637751715284422754
#M637781733401871349
#M638696812185532737
#M638076174031232930
#M638412556752732291
target_id <- "M638412556752732291"   # ← 改成你要画的 stay_id


patient_data <- Lc_data_clean %>%
  filter(stay_id == target_id) %>%
  arrange(time1) %>%
  mutate(segment = row_number())   # 每段自动编号 1,2,3,...

# ==== 2️⃣ 检查数据 ====
print(head(patient_data))
cat("数据点数量：", nrow(patient_data), "\n")

# ==== 3️⃣ 绘制轨迹图 ====
#___________________________________________________________________________________
# 假设 patient_data 已经包含 target_id 患者数据
# 先计算缩放因子，将 Bili_Hb_ratio 映射到 inflation_rate 的范围
range_infl <- range(patient_data$inflation_rate, na.rm = TRUE)
range_bili <- range(patient_data$Bili_Hb_ratio, na.rm = TRUE)

scale_factor <- diff(range_infl) / diff(range_bili)

p1 <- ggplot(patient_data, aes(x = time1)) +
  # inflation_rate 原始曲线
  geom_line(aes(y = inflation_rate, color = "Inflation rate"), size = 1.4) +
  
  # Bili_Hb_ratio 缩放到 inflation_rate 范围
  geom_line(aes(y = (Bili_Hb_ratio - min(Bili_Hb_ratio)) * scale_factor + min(range_infl), 
                color = "Bili/Hb ratio"), 
            size = 1.2, linetype = "dashed") +
  geom_point(aes(y = (Bili_Hb_ratio - min(Bili_Hb_ratio)) * scale_factor + min(range_infl), 
                 color = "Bili/Hb ratio"), 
             size = 2, shape = 17) +
  
  # 主题与标签
  theme_classic(base_size = 14) +
  theme(
    aspect.ratio = 0.75,
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(face = "bold"),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = c(0.65, 0.85),
    legend.title = element_blank(),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = alpha("white", 0.3), color = NA)
  ) +
  labs(
    title = '(A1)',
    x = "Time(hours)",
    y = "Inflation rate",
    color = "Variable"
  ) +
  scale_color_manual(values = c("Inflation rate" = "#2C7BB6", "Bili/Hb ratio" = "#D93F49")) +
  
  # 设置副坐标轴
  scale_y_continuous(
    sec.axis = sec_axis(~ (. - min(range_infl)) / scale_factor + min(range_bili),
                        name = "")
  )
print(p1)

p2 <- ggplot(patient_data, aes(x = inflation_rate, y = Bili_Hb_ratio)) +
  geom_path(color = "#2C7BB6", linewidth = 1.2, arrow = arrow(length = unit(0.15, "inches"))) +  # 连线+方向箭头
  geom_point(size = 2, color = "#D7191C") +  # 每个点
  geom_text(aes(label = segment), vjust = -1, size = 4) +  # 在点上方标注1,2,3...
  
  labs(
    title = '(A2)',
    x = "Inflation rate",
    y = "HTR"
  ) +
  theme_classic(base_size = 14) +
  theme(
    aspect.ratio = 1,
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
    axis.title = element_text(face = "bold"),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none"
  )

print(p2)



final_plot1 <- p1+p2
final_plot1


