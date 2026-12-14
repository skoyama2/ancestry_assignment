library(class)
library(patchwork)
library(tidyverse)
library(data.table)
library(randomForest)

args = commandArgs(trailingOnly = TRUE)
dataset = args[1]
pcs = paste0("PC", 1:10)

pop = fread("../out/gnomad_meta_ancestry.tsv", colClasses = c(s = "character")) %>%
  select(IID = s, pop)

# Select score columns by name while preserving sample IDs as text.
train = fread(paste0("../out/", dataset, ".hgdp1kgp_shared.sscore"), colClasses = "character")
colnames(train) = sub("_AVG$", "", sub("^#", "", colnames(train)))
train = train %>% select(IID, all_of(pcs)) %>% mutate(across(all_of(pcs), as.numeric))

stopifnot(!anyDuplicated(train$IID), !anyDuplicated(pop$IID), all(train$IID %in% pop$IID))
train = merge(train, pop, by = "IID")
train$pop = factor(train$pop)

test = fread(paste0("../out/", dataset, ".qced.shared.sscore"), colClasses = "character")
colnames(test) = sub("_AVG$", "", sub("^#", "", colnames(test)))
test = test %>% select(IID, all_of(pcs)) %>% mutate(across(all_of(pcs), as.numeric))
stopifnot(!anyDuplicated(test$IID))

set.seed(1111)
test$knn = knn(select(train, all_of(pcs)), select(test, all_of(pcs)), train$pop)

set.seed(1111)
mdl = randomForest(pop ~ PC1+PC2+PC3+PC4+PC5+PC6+PC7+PC8+PC9+PC10,
                   ntree = 10000, data = train)

prob = predict(mdl, test, "prob")

# Keep one prediction per sample, including when RF vote fractions are tied.
out = data.frame(IID = test$IID, prob) %>%
  gather(rf, pred, -IID) %>%
  group_by(IID) %>%
  slice_max(pred, n = 1, with_ties = FALSE) %>%
  mutate(rf_99 = ifelse(pred <= 0.99, NA, rf),
         rf_90 = ifelse(pred <= 0.90, NA, rf),
         rf_80 = ifelse(pred <= 0.80, NA, rf)) %>%
  ungroup() %>%
  rename(rf_max = rf, rf_pred = pred) %>%
  select(IID, rf_pred, rf_max, rf_99, rf_90, rf_80) %>%
  merge(test %>% select(IID, knn), by = "IID")

fwrite(out, paste0("../out/", dataset, ".ancestry.tsv"),
       sep = "\t", quote = FALSE, na = "NA")

pca = test %>% select(IID, all_of(pcs))
fwrite(pca, paste0("../out/", dataset, ".PCs_KGP.tsv"), sep = "\t", quote = FALSE)

# Projected PCA plots.
plt = merge(out, pca, by = "IID")

g1 = plt %>% ggplot(aes(x = PC1, y = PC2, color = knn)) + geom_point()
g2 = plt %>% ggplot(aes(x = PC1, y = PC3, color = knn)) + geom_point()

png(paste0("../out/", dataset, ".qced.shared.png"), width = 2400, height = 1200, res = 300)
print(g1 | g2)
dev.off()

# Within-cohort PCA and outlier plots.
insample = fread(paste0("../out/", dataset, ".qced.shared.insample.eigenvec"), colClasses = "character")
colnames(insample) = sub("^#", "", colnames(insample))
insample = insample %>% select(IID, all_of(pcs)) %>% mutate(across(all_of(pcs), as.numeric))
stopifnot(!anyDuplicated(insample$IID), setequal(test$IID, insample$IID))

fwrite(insample, paste0("../out/", dataset, ".PCs_InSample.tsv"), sep = "\t", quote = FALSE)

outlier = insample %>%
  gather(key, value, -IID) %>%
  filter(value < -0.4 | value > 0.4) %>%
  pull(IID) %>% unique()

insample$outlier = insample$IID %in% outlier

g1 = insample %>% ggplot(aes(x = PC1, y = PC2, color = outlier)) +
  geom_point() + theme(legend.position = "none")
g2 = insample %>% ggplot(aes(x = PC1, y = PC3, color = outlier)) +
  geom_point() + theme(legend.position = "none")
g3 = insample %>% ggplot(aes(x = PC1, y = PC4, color = outlier)) + geom_point()

png(paste0("../out/", dataset, ".insample.png"), width = 1200, height = 400)
print(g1 | g2 | g3)
dev.off()

g = insample %>%
  gather(key, value, -c(IID, outlier)) %>%
  ggplot(aes(x = value, y = 1, color = outlier)) +
  geom_point() +
  geom_vline(xintercept = c(-0.4, 0.4)) +
  facet_grid(key ~ .)

png(paste0("../out/", dataset, ".insample_pc10.png"), width = 1200, height = 2400)
print(g)
dev.off()

fwrite(data.frame(outlier), paste0("../out/", dataset, ".outlier.txt"),
       quote = FALSE, col.names = FALSE)

wt = fread(paste0("../out/", dataset, ".qced.shared.insample.eigenvec.allele"))

g = wt %>%
  select(ID, all_of(pcs)) %>%
  mutate(X = 1:n()) %>%
  gather(key, value, -c(X, ID)) %>%
  ggplot(aes(x = X, y = value)) +
  geom_point() +
  facet_grid(key ~ .)

png(paste0("../out/", dataset, ".insample.wt.png"), width = 1200, height = 6000)
print(g)
dev.off()
