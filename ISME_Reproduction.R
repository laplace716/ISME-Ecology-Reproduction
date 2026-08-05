# ==============================================================================
# 顶刊文献复现：植物入侵的菌根共生机制 (R语言实战)
# 项目: R语言数据分析实战训练
# 作者: laplace716
# ==============================================================================

# 0. 加载必要的 R 包
library(readxl)
library(lme4)
library(lmerTest)
library(dplyr)
library(ggplot2)

# 1. 导入原始数据
file_path <- "41396_2021_894_moesm1_esm.xlsx"

# ==============================================================================
# 第一部分：同质园实验 (Table 1) - 验证定殖率差异
# ==============================================================================
cg_data <- read_excel(file_path, sheet = "CG")
colnames(cg_data) <- c("Origin", "Population", "Plant", "Time", "AMF", "Mass")

model_cg <- lmer(AMF ~ Origin * Time + (1 | Origin:Population), data = cg_data)
print("------ Table 1: 同质园实验 ANOVA ------")
print(anova(model_cg))

# ==============================================================================
# 第二部分：根系分泌物实验 (Table 2) - 对数转换处理偏态数据
# ==============================================================================
re_data <- read_excel(file_path, sheet = "RE")
colnames(re_data) <- c("Origin", "Population", "Plant", "Time", "Chemicals", "Rate", "Amount", "RootMass", "Concentration")
re_data$Chemicals <- trimws(re_data$Chemicals) # 清除多余空格

re_quercetin <- subset(re_data, Chemicals == "Quercetin")
model_re <- lmer(log(Concentration) ~ Origin * Time + (1 | Origin:Population), data = re_quercetin)
print("------ Table 2: 槲皮素分泌 ANOVA ------")
print(anova(model_re))

# ==============================================================================
# 第三部分：机制可视化 (Figure 1A) - 绘制双向误差棒
# ==============================================================================
# 数据合并
cg_summary <- cg_data %>% group_by(Origin, Time) %>% summarise(AMF_mean = mean(AMF, na.rm=TRUE), AMF_se = sd(AMF, na.rm=TRUE)/sqrt(n()), .groups="drop")
re_summary <- re_data %>% group_by(Origin, Time, Chemicals) %>% summarise(Conc_mean = mean(Concentration, na.rm=TRUE), Conc_se = sd(Concentration, na.rm=TRUE)/sqrt(n()), .groups="drop")
merged_data <- inner_join(cg_summary, re_summary, by = c("Origin", "Time"))
plot_data <- subset(merged_data, Chemicals == "Quercetin")

# 绘图
fig1a <- ggplot(plot_data, aes(x = Conc_mean, y = AMF_mean, color = Origin)) +
  geom_errorbarh(aes(xmin = Conc_mean - Conc_se, xmax = Conc_mean + Conc_se), height = 0.5, size = 0.8) +
  geom_errorbar(aes(ymin = AMF_mean - AMF_se, ymax = AMF_mean + AMF_se), width = 0.1, size = 0.8) +
  geom_point(size = 4, shape = 16) +
  scale_color_manual(values = c("CH" = "#D9534F", "US" = "#5BC0DE"), labels = c("Native (China)", "Introduced (US)")) +
  labs(x = "Quercetin in exudates (μg/g)", y = "Mycorrhizal colonization (%)", color = "Population") +
  theme_classic()
print(fig1a)

# ==============================================================================
# 第四部分：分泌物添加实验 (Table 3) - 复杂模型择优与数据排雷
# ==============================================================================
e_data <- read_excel(file_path, sheet = "E")
colnames(e_data) <- c("pot", "V", "E", "EP", "T", "TP", "S", "H", "Tmyco", "Tmass")

# 核心排雷：统一大小写，因变量转数值
e_data$H <- toupper(e_data$H)
e_data$Tmyco <- as.numeric(e_data$Tmyco)

factor_cols <- c("V", "E", "EP", "T", "TP", "S", "H")
e_data[factor_cols] <- lapply(e_data[factor_cols], as.factor)

# 模型简化：剔除方差为 0 的随机效应，仅保留 (1 | V:S)
model_e_optimal <- lmer(Tmyco ~ T * V * E * H + (1 | V:S), data = e_data)
print("------ Table 3: 分泌物添加实验 ANOVA (最优模型) ------")
print(anova(model_e_optimal))