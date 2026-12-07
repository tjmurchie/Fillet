# Generates vegan_golden.json (the reference values the community engine tests compare against).
# Run once (R + vegan + jsonlite are NOT needed at test time):
#   Rscript gen_vegan_golden.R <this directory>
# Derived from the 2026-12-01 community audit's a2_vegan.R.  vegan 2.7.5.
suppressPackageStartupMessages({library(vegan); library(jsonlite)})
d <- commandArgs(trailingOnly = TRUE)[1]
m <- as.matrix(read.delim(file.path(d, "matrix_15x12.tsv"), row.names = 1))
meta <- read.delim(file.path(d, "meta_15x12.tsv"))
x <- t(m)                       # samples x taxa
g <- factor(meta$group)
rows <- function(M) unname(lapply(seq_len(nrow(M)), function(i) as.numeric(M[i, ])))
out <- list(vegan_version = as.character(packageVersion("vegan")))

out$dist <- list(
  bray = rows(as.matrix(vegdist(x, "bray"))),
  jaccard = rows(as.matrix(vegdist(x, "jaccard", binary = TRUE))),
  horn = rows(as.matrix(vegdist(x, "horn"))),
  hellinger = rows(as.matrix(dist(decostand(x, "hellinger")))),
  aitchison = rows(as.matrix(vegdist(x + 0.5, "aitchison"))),
  pearson = rows(as.matrix(as.dist(1 - cor(t(x / rowSums(x))))))
)
pc <- wcmdscale(vegdist(x, "bray"), eig = TRUE)
ev <- pc$eig
out$pcoa_bray <- list(eig = as.numeric(ev), varexp_pos = as.numeric(ev[ev > 0] / sum(ev[ev > 0])))
set.seed(1)
a <- adonis2(vegdist(x, "bray") ~ g, permutations = 999)
out$adonis2_bray <- list(F = a$F[1], R2 = a$R2[1], p = a$`Pr(>F)`[1])
an <- anosim(vegdist(x, "bray"), g, permutations = 999)
out$anosim_bray <- list(R = an$statistic, p = an$signif)
anj <- anosim(vegdist(x, "jaccard", binary = TRUE), g, permutations = 999)
out$anosim_jaccard <- list(R = anj$statistic, p = anj$signif)
bd_out <- function(dd) {
  bd <- betadisper(dd, g, type = "centroid")
  av <- anova(bd)
  list(F = av$`F value`[1], p = av$`Pr(>F)`[1], distances = as.numeric(bd$distances),
       group_means = as.list(tapply(bd$distances, g, mean)))
}
out$betadisper_bray <- bd_out(vegdist(x, "bray"))
out$betadisper_jaccard <- bd_out(vegdist(x, "jaccard", binary = TRUE))

out$alpha <- list(
  shannon = as.numeric(diversity(x, "shannon")),
  simpson = as.numeric(diversity(x, "simpson")),
  pielou = as.numeric(diversity(x, "shannon") / log(specnumber(x))),
  fisher = as.numeric(fisher.alpha(x)),
  ace = as.numeric(estimateR(x)["S.ACE", ]),
  observed = as.numeric(specnumber(x))
)
dmin <- min(rowSums(x))
out$rarefy <- list(depth = dmin, values = as.numeric(rarefy(x, dmin)))
ef <- envfit(pc$points[, 1:2], meta$age, permutations = 999)
out$envfit_pcoa <- list(r2 = as.numeric(ef$vectors$r), coords = rows(pc$points[, 1:2]))

# Kruskal stress-1 of a fixed configuration (Bray distances have no ties here)
dd <- as.numeric(vegdist(x, "bray"))
cfg <- cmdscale(vegdist(x, "bray"), k = 2)
dc <- as.numeric(dist(cfg))
o <- order(dd)
yf <- isoreg(dc[o])$yf
out$stress1_config <- list(coords = rows(cfg), stress1 = sqrt(sum((dc[o] - yf)^2) / sum(dc^2)))
mm <- monoMDS(vegdist(x, "bray"), k = 2, try = 20, maxit = 500)
out$monomds_bray <- list(stress = as.numeric(mm$stress))

# betadisper with clearly unequal dispersion (group B 5x more spread)
pts <- read.delim(file.path(d, "points_betadisper.tsv"))
gp <- factor(pts$group)
bdp <- betadisper(dist(pts[, c("x", "y", "z")]), gp, type = "centroid")
avp <- anova(bdp)
out$betadisper_unequal <- list(F = avp$`F value`[1], p = avp$`Pr(>F)`[1],
                               group_means = as.list(tapply(bdp$distances, gp, mean)))

# perfect separation (identical replicates in two distinct communities)
mp <- as.matrix(read.delim(file.path(d, "matrix_perfect_sep.tsv"), row.names = 1))
xp <- t(mp)
gq <- factor(c("A", "A", "A", "B", "B", "B"))
set.seed(1)
ap <- adonis2(vegdist(xp, "bray") ~ gq, permutations = 999)
out$adonis2_perfect <- list(F = ifelse(is.finite(ap$F[1]), ap$F[1], "Inf"), R2 = ap$R2[1], p = ap$`Pr(>F)`[1])
anp <- anosim(vegdist(xp, "bray"), gq, permutations = 999)
out$anosim_perfect <- list(R = anp$statistic, p = anp$signif)

write(toJSON(out, digits = NA, auto_unbox = TRUE, na = "string"), file.path(d, "vegan_golden.json"))
cat("wrote", file.path(d, "vegan_golden.json"), "\n")
