# ANOVA on offspring sim
library(tidyverse)
library(car)
library(WRS2)

# read in data
all <- read.table("slim/output/offspring/log/offspring_parent_gd.txt", header = T)

# test homogeneity of variance
leveneTest(ho ~ f, data = all)
# significant rip

# anova
model <- aov(ho ~ f, data = all)
plot(model, which = 2)
# not normal rip

# try Welch for non-equal variance
model <- oneway.test(ho ~ f, data = all, var.equal = FALSE)
model

# try robust anova
t1waybt(ho ~ f, data = all, tr = 0.2, nboot = 2000) # 2000 bootstraps, 59.5% variance explained, effect size 0.772
mcppb20(ho ~ f, data = all, tr = 0.2, nboot = 2000)
#               psihat ci.lower ci.upper p-value
# 1 vs. 2      0.14426  0.14231  0.14632       0
# 1 vs. wild   0.24279  0.22645  0.26278       0
# 1 vs. zoo    0.28122  0.27623  0.28639       0
# 2 vs. wild   0.09853  0.08246  0.11898       0
# 2 vs. zoo    0.13696  0.13187  0.14230       0
# wild vs. zoo 0.03842  0.01830  0.05531       0
t1waybt(roh ~ f, data = all, tr = 0.2, nboot = 2000) # 2000 bootstraps, 98.1% variance explained, effect size 0.991
mcppb20(roh ~ f, data = all, tr = 0.2, nboot = 2000)
#               psihat ci.lower ci.upper p-value
# 1 vs. 2      -0.08734 -0.08884 -0.08592       0
# 1 vs. wild   -0.29080 -0.34338 -0.25300       0
# 1 vs. zoo    -0.01783 -0.04207 -0.00615       0
# 2 vs. wild   -0.20345 -0.25552 -0.16542       0
# 2 vs. zoo     0.06951  0.04534  0.08133       0
# wild vs. zoo  0.27297  0.22817  0.32670       0