# ---------------------------------------------------------------------------
# Rhod-2 integrated density: LP vs HP before and after FCCP, paired tests and
# a linear mixed model with cell as random effect (Figure 5D).
# Paths below point to the original analysis machine. Set PROJECT_DIR to the
# folder holding the input data before running.
# ---------------------------------------------------------------------------

suppressPackageStartupMessages({ library(readxl); library(dplyr); library(tidyr) })
f <- "/path/to/LLC1_data/Calcio/RHOD2/imagej_data.xlsx"
df <- suppressMessages(read_excel(f)); names(df) <- tolower(gsub("[^A-Za-z0-9]+", "_", names(df)))
num <- function(x) as.numeric(gsub(",", ".", as.character(x)))
df$passage <- factor(tools::toTitleCase(tolower(df$passage)), levels = c("Low", "High")); df$condition <- factor(tolower(df$condition), levels = c("before", "after"))
df$uid <- paste(df$passage, df$image_id, df$cell_id)
for (v in c("mean", "se_al_promedio", "intden", "densidad_cluster")) {
  df$y <- num(df[[v]])
  cat("\n=====", v, "\n"); print(df %>% group_by(passage, condition) %>% summarise(n = sum(!is.na(y)), mean = mean(y, na.rm = TRUE), med = median(y, na.rm = TRUE), .groups = "drop"))
  w <- df %>% select(uid, passage, condition, y) %>% pivot_wider(names_from = condition, values_from = y)
  for (c in c("before", "after")) { x <- w[[c]][w$passage == "Low"]; z <- w[[c]][w$passage == "High"]
    cat(sprintf("  %s LP vs HP: Student p=%.4g Welch p=%.4g MW p=%.4g\n", c, t.test(x, z, var.equal = TRUE)$p.value, t.test(x, z)$p.value, wilcox.test(x, z, exact = FALSE)$p.value)) }
  for (g in c("Low", "High")) { s <- w[w$passage == g, ]; cat(sprintf("  %s before vs after paired t p=%.4g\n", g, t.test(s$after, s$before, paired = TRUE)$p.value)) }
  if (requireNamespace("lmerTest", quietly = TRUE)) { m <- lmerTest::lmer(y ~ passage * condition + (1 | uid), data = df); print(anova(m)) }
}
