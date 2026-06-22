# ========================================================================
# Figure 5 v2: ADOD 四因素分解(师兄全年龄 + 9 因素 + 我们的归一化呈现)
# ------------------------------------------------------------------------
# 方法:Das Gupta 4-factor decomposition(全年龄 20 组,符合 GBD 标准做法)
#        A=全人口规模 / B=全年龄结构 / C=风险消除率 / D=风险效应(PAF/(1-PAF))
# 数据:复用师兄已生成的 9 因素结果 Demo/ADOD_2.csv
#        (师兄分解算法见 Demo/02 4-factor decomposition analysis.R)
# 呈现:0-100% stacked bars(各组分占总变化的相对贡献,归一化加和=100%)
# 配色:Okabe-Ito 色盲安全调色板(与项目其他 figure 一致)
# 输出:生成图表/Figure5_Metabolic4way_v2.{pdf,png}
# ------------------------------------------------------------------------
# 运行方式(从项目根目录):
#   & "F:\tool of research\R studio\R\R-4.6.0\bin\x64\Rscript.exe" 分析脚本/R/figure_fourway_v2.R
# ========================================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  # ggtext 用于在 y 轴 label 混合 bold(L0/L1)与 plain(L2)
  if (!requireNamespace("ggtext", quietly = TRUE)) {
    install.packages("ggtext", repos = "https://cloud.r-project.org")
  }
  library(ggtext)
})

# ---- 路径 ----
proj_root <- normalizePath(getwd())
input_csv <- file.path(proj_root,
  "神经退行性改变/GBD 2023- China Neurological disorders/GBD 2023- China Neurological disorders/Demo/ADOD_2.csv")
output_dir <- file.path(proj_root, "生成图表")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 读师兄结果 ----
res <- read.csv(input_csv, encoding = "UTF-8", check.names = FALSE)
cat("已读取 ADOD_2.csv,行数 =", nrow(res), "\n")
cat("rei_name 列:\n"); print(res$rei_name)

# ---- Okabe-Ito 配色(与 palette.py 同步)----
OI <- list(
  growth       = "#E69F00",  # orange   - Population growth
  ageing       = "#009E73",  # green    - Population ageing
  risk_deleted = "#9A9A9A",  # grey     - Risk-deleted DALY rate
  exposure     = "#CC79A7"   # purple   - Risk-factor exposure (PAF)
)

# ---- 归一化:各组分 p_X / p_总变化 × 100,加和 = 100% ----
# (师兄 p_X 是相对 1990 基准的 %;这里转成"组分占总变化的相对贡献")
plot_data <- res %>%
  mutate(
    norm_growth       = p_人口规模  / p_总变化 * 100,
    norm_ageing       = p_年龄结构  / p_总变化 * 100,
    norm_risk_deleted = p_风险消除率 / p_总变化 * 100,
    norm_exposure     = p_风险效应  / p_总变化 * 100,
    # 师兄 unit 含 ÷100 因子(经核对 BMI 等量级),还原 → 真实 DALYs
    abs_change_DALYs  = 总变化 * 100,
    rel_growth_pct    = p_总变化  # 相对 1990 的增长率(%)
  ) %>%
  select(rei_name, norm_growth, norm_ageing, norm_risk_deleted, norm_exposure,
         abs_change_DALYs, rel_growth_pct)

cat("\n归一化各组分(应加和 = 100):\n")
plot_data %>%
  mutate(check_sum = norm_growth + norm_ageing + norm_risk_deleted + norm_exposure) %>%
  select(rei_name, norm_growth, norm_ageing, norm_risk_deleted, norm_exposure, check_sum) %>%
  print()

# ---- 长格式 ----
plot_long <- plot_data %>%
  pivot_longer(cols = starts_with("norm_"), names_to = "factor", values_to = "pct") %>%
  mutate(
    factor = factor(factor,
                    levels = c("norm_growth", "norm_ageing",
                               "norm_risk_deleted", "norm_exposure"),
                    labels = c("Change due to population growth",
                               "Change due to population ageing",
                               "Change due to risk-deleted DALY rate",
                               "Change due to risk-factor exposure"))
  )

# 风险因素层级缩进(消除"9 个并列风险"误解):
#   L0 (root)         = "All risk factors"           — 全黑、粗体
#   L1 (parent group) = Environmental / Behavioral / Metabolic — 无缩进
#   L2 (specific)     = Air pollution / Tobacco / Alcohol / FPG / BMI — 加 "  └ " 缩进
# 顺序自下而上(BMI → All;最具体在底、最汇总在顶);ggplot factor levels 顺序与显示一致
rei_order_raw <- c("High body-mass index", "High fasting plasma glucose", "Metabolic risks",
                   "High alcohol use", "Tobacco", "Behavioral risks",
                   "Air pollution", "Environmental/occupational risks", "All risk factors")
# tree 字符:├ = 中间子项,└ = 最后子项;ggplot 自下而上显示,所以 levels 顺序反着
# 用 markdown 表达 styling:**...** = 粗体(L0/L1),普通文本 = 不加粗(L2)
# element_markdown() (ggtext) 会渲染 markdown
# 用 character keys 作为 factor levels(简单 ASCII 防 ggplot 报错),
# 用 expression() bold/plain 作为显示 labels(plotmath,base R,无 ggtext 依赖)
rei_order_lbl <- c("L2_BMI", "L2_FPG", "L1_Metabolic",
                   "L2_Alcohol", "L2_Tobacco", "L1_Behavioral",
                   "L2_AirPol", "L1_Environmental", "L0_All")
relabel <- setNames(rei_order_lbl, rei_order_raw)
plot_long$rei_name <- factor(relabel[as.character(plot_long$rei_name)], levels = rei_order_lbl)
plot_data$rei_name <- factor(relabel[as.character(plot_data$rei_name)], levels = rei_order_lbl)
rei_order <- rei_order_lbl

# 显示用 expression:L0/L1 bold,L2 plain + 缩进(无 tree 字符,按用户要求)
y_axis_labels <- c(
  L2_BMI         = expression(plain("    High body-mass index")),
  L2_FPG         = expression(plain("    High fasting plasma glucose")),
  L1_Metabolic   = expression(bold("Metabolic risks")),
  L2_Alcohol     = expression(plain("    High alcohol use")),
  L2_Tobacco     = expression(plain("    Tobacco")),
  L1_Behavioral  = expression(bold("Behavioral risks")),
  L2_AirPol      = expression(plain("    Air pollution")),
  L1_Environmental = expression(bold("Environmental/occupational risks")),
  L0_All         = expression(bold("All risk factors"))
)

# ---- 绘图 ----
p <- ggplot(plot_long, aes(x = pct, y = rei_name, fill = factor)) +
  # 堆叠条(reverse=TRUE 让 growth 在左、exposure 在右,符合阅读习惯)
  geom_col(position = position_stack(reverse = TRUE),
           width = 0.65, color = "white", linewidth = 0.4) +
  # 0% 参考线
  geom_vline(xintercept = 0, linewidth = 0.4, color = "#444444") +
  # 100% 参考线(灰色虚线)
  geom_vline(xintercept = 100, linewidth = 0.4, color = "#888888", linetype = "dashed") +
  # 右侧绝对增量 + 相对增长率标注(放在 panel 外:x=158 > panel 上限 150,clip=off 才能显示)
  geom_text(data = plot_data,
            aes(x = 158, y = rei_name,
                label = sprintf("%+.0fk DALYs  (%+.0f%%)",
                                abs_change_DALYs / 1000, rel_growth_pct)),
            inherit.aes = FALSE,
            hjust = 0, size = 3.0, color = "#222222", family = "Arial") +
  # 右侧列标题(在 All risk factors 行之上,2 行 + 在 panel 外)
  geom_text(data = data.frame(x = 158, y = length(rei_order) + 0.9,
                              label = "Net change in attributable\nDALYs (1990–2023)"),
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, vjust = 0.5,
            size = 2.7, fontface = "bold", color = "#444444", family = "Arial",
            lineheight = 0.9) +
  scale_fill_manual(values = c(OI$growth, OI$ageing, OI$risk_deleted, OI$exposure)) +
  scale_x_continuous(breaks = c(-50, 0, 50, 100, 150),
                     expand = c(0, 0)) +
  scale_y_discrete(labels = y_axis_labels) +
  # panel 视觉范围 = -50~150(对齐 LDL-C JACC 2026 Fig 3B);clip=off 让右侧标签能画在 panel 外
  coord_cartesian(xlim = c(-50, 150), clip = "off") +
  labs(x = "Contribution to change in ADOD attributable DALYs, 1990–2023 (%)",
       y = NULL, fill = NULL) +
  theme_minimal(base_size = 9.5, base_family = "Arial") +
  theme(
    legend.position = "bottom",
    legend.justification = "center",     # 显式相对整图水平居中
    legend.box.just = "center",
    legend.text = element_text(size = 8.8),
    legend.box.spacing = unit(0.1, "lines"),
    axis.text.y = element_text(size = 9.5, color = "#222222"),  # sans-serif 默认;bold 由 expression 控制
    axis.text.x = element_text(size = 9.0),
    axis.title.x = element_text(size = 9.5, face = "bold", hjust = 0.5,   # x 轴标题居中
                                margin = margin(t = 6)),
    panel.grid.major.x = element_line(color = "#ECECEC", linewidth = 0.5),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.margin = margin(t = 12, r = 165, b = 4, l = 4)  # 右 margin 留空间给 panel 外的数值标签 + 列标题
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# ---- 输出 ----
out_pdf <- file.path(output_dir, "Figure5_Metabolic4way_v2.pdf")
out_png <- file.path(output_dir, "Figure5_Metabolic4way_v2.png")

# PNG 用 cairo 类型(让 ggtext 的 element_markdown 渲染 bold)
ggsave(out_png, p, width = 9.5, height = 4.4, units = "in",
       dpi = 220, bg = "white", type = "cairo")
pdf_result <- try(ggsave(out_pdf, p, width = 9.5, height = 4.4, units = "in", device = cairo_pdf),
                  silent = TRUE)
if (inherits(pdf_result, "try-error")) {
  cat("\n⚠️ PDF 写失败(可能被 PDF reader 占用),请关闭后手动重跑;PNG 已成功生成。\n")
}

cat("\n✅ Saved:\n  ", out_pdf, "\n  ", out_png, "\n")
