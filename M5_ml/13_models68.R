# M5-2: portable port of dcy handover 34276 main.R (图4A 68-model chain, 99 models x 7 cohorts)
# Original logic preserved: same seeds, same model settings, same spec table; only paths made portable
# and progress logging added. Run: Rscript --vanilla --encoding=UTF-8 code/M5_ml/13_models68.R
args <- commandArgs(trailingOnly = FALSE)
fa <- grep("^--file=", args, value = TRUE)
scriptDir <- dirname(normalizePath(sub("^--file=", "", fa[1]), winslash = "/"))
root <- normalizePath(file.path(scriptDir, "..", ".."), winslash = "/")
setwd(root)
inp <- file.path(root, "data", "M5_ml", "inputs")
out <- file.path(root, "out", "M5_ml", "68models")
res <- file.path(out, "results"); logd <- file.path(out, "logs")
dir.create(res, recursive = TRUE, showWarnings = FALSE)
dir.create(logd, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({library(glmnet);library(pROC);library(MASS);library(e1071);library(randomForestSRC);library(gbm);library(xgboost);library(plsRglm)})
options(warn = 1)
sink(file.path(logd, "stdout.txt"), split = TRUE)
ts <- function() format(Sys.time(), "%H:%M:%S")
cat(ts(), "START 13_models68.R\n")

cohorts <- c('Discovery','GSE126848','GSE130970','GSE162694','GSE48452','GSE260666','GSE126848_obese')
ds <- setNames(lapply(cohorts, function(co) read.delim(file.path(inp, paste0(co, '_z.tsv')), check.names = FALSE, row.names = 1)), cohorts)
x <- as.matrix(ds$Discovery[, -1]); y <- ds$Discovery$label; yy <- factor(y, levels = c(0, 1))
genes <- colnames(x)
getcv <- function(xx, alpha) { set.seed(123456); cv.glmnet(xx, y, family = 'binomial', alpha = alpha, nfolds = 10) }
models <- list(); stats <- list(); preds <- list(); reg <- list(); errors <- list()
scoreout <- function(nm, ss, gs, setting) {
  for (co in cohorts) {
    yy <- ds[[co]]$label; pr <- as.numeric(ss[[co]])
    stopifnot(length(pr) == length(yy), all(is.finite(pr)))
    r <- roc(yy, pr, levels = c(0, 1), direction = '<', quiet = TRUE)
    ci <- as.numeric(ci.auc(r, method = 'delong'))
    set.seed(20261212)
    cb <- if (nm %in% spec$Model) rep(NA_real_, 3) else as.numeric(ci.auc(r, method = 'bootstrap', boot.n = 1000, boot.stratified = TRUE))
    p <- wilcox.test(pr[yy == 1], pr[yy == 0], exact = FALSE, correct = TRUE)$p.value
    stats[[length(stats) + 1]] <<- data.frame(model = nm, cohort = co, n = length(yy), n_control = sum(yy == 0), n_case = sum(yy == 1),
      auc = as.numeric(auc(r)), ci_low = ci[1], ci_high = ci[3], boot_low = cb[1], boot_high = cb[3], p_mwu = p)
    preds[[length(preds) + 1]] <<- data.frame(model = nm, cohort = co, sample = rownames(ds[[co]]), label = yy, score = pr)
  }
  reg[[length(reg) + 1]] <<- data.frame(model = nm, genes = paste(gs, collapse = ';'), n_genes = length(gs), settings = setting)
  write.table(do.call(rbind, stats), file.path(res, 'recomputed_auc.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
  write.table(do.call(rbind, preds), file.path(res, 'sample_predictions.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
  write.table(do.call(rbind, reg), file.path(res, 'model_registry.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
}

spec <- data.frame(Model = character())
for (g in c('MGLL', 'CHRNB1', 'USP30')) scoreout(paste0(g, ' alone'), lapply(ds, function(d) d[[g]]), g, 'High expression = case; no fit')
cv3 <- getcv(x[, c('CHRNB1', 'MGLL', 'USP30')], 0)
b <- as.matrix(coef(cv3, s = 'lambda.min'))
write.table(data.frame(term = rownames(b), beta = b[, 1], lambda = cv3$lambda.min), file.path(res, 'ridge3_coefficients.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
scoreout('3-gene Ridge refitted', lapply(ds, function(d) predict(cv3, as.matrix(d[, c('CHRNB1', 'MGLL', 'USP30')]), s = 'lambda.min', type = 'response')), c('CHRNB1', 'MGLL', 'USP30'), 'seed 123456; 10-fold CV alpha=0 lambda.min')
scoreout('3-gene Ridge manuscript weights', lapply(ds, function(d) as.matrix(d[, c('CHRNB1', 'MGLL', 'USP30')]) %*% c(.735, .364, .339)), c('CHRNB1', 'MGLL', 'USP30'), 'Published rounded frozen weights; linear predictor, no refit')

set.seed(123456); cat(ts(), "step() ...\n"); stepfit <- step(glm(y ~ ., data = as.data.frame(x), family = binomial()), direction = 'both', trace = 0)
cat(ts(), "lasso cv ...\n"); lc <- getcv(x, 1)
cat(ts(), "rfsrc importance ...\n"); set.seed(123456); rfsel <- rfsrc(yy ~ ., data = data.frame(x, yy), ntree = 1000, nodesize = 5, importance = TRUE, proximity = FALSE, forest = TRUE, nthread = 1)
imp <- rfsel$importance; if (is.matrix(imp)) imp <- imp[, 1]
sets <- list(All7 = genes, `Stepglm[both]` = setdiff(names(coef(stepfit)), '(Intercept)'),
  Lasso = setdiff(rownames(coef(lc, s = 'lambda.min'))[as.vector(coef(lc, s = 'lambda.min') != 0)], '(Intercept)'),
  `Lasso[1se]` = setdiff(rownames(coef(lc, s = 'lambda.1se'))[as.vector(coef(lc, s = 'lambda.1se') != 0)], '(Intercept)'),
  RF = names(imp)[imp > 0])
write.table(data.frame(selector = names(sets), genes = sapply(sets, paste, collapse = ';')), file.path(res, 'reselected_features.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)
print(sets)
set.seed(123456); rfalt <- randomForest::randomForest(x, yy, importance = TRUE, ntree = 1000)
importanceAlt <- sort(randomForest::importance(rfalt)[, 'MeanDecreaseAccuracy'], decreasing = TRUE)
altgenes <- names(importanceAlt)[importanceAlt > 0]
write.table(data.frame(gene = genes, rfsrc = imp[genes], rf_MDA = importanceAlt[genes]), file.path(res, 'rf_diagnostics.tsv'), row.names = FALSE, quote = FALSE, sep = '\t')

spec <- read.delim(file.path(inp, 'spec_68models.tsv'), check.names = FALSE)
spec <- spec[spec$Selector != 'Reference', ]; spec <- spec[order(spec$Selector, spec$Classifier), ]
second <- spec[spec$Selector == 'RF', ]; second$Model <- paste0('FixedSubset:', second$Model)
third <- spec[spec$Selector == 'RF', ]; third$Model <- paste0('Permutation:', third$Model)
spec <- rbind(spec, second, third)
cat(ts(), "n candidate models:", nrow(spec), "\n")
for (i in seq_len(nrow(spec))) {
  nm <- spec$Model[i]; cl <- spec$Classifier[i]; gs <- sets[[spec$Selector[i]]]
  if (startsWith(nm, 'FixedSubset:')) gs <- strsplit(spec$Genes[i], ';')[[1]]
  if (startsWith(nm, 'Permutation:')) gs <- altgenes
  xx <- x[, gs, drop = FALSE]; newx <- lapply(ds, function(d) as.matrix(d[, gs, drop = FALSE])); set.seed(123456)
  cat(ts(), i, '/', nrow(spec), nm, 'features', paste(gs, collapse = ','), '\n'); flush.console()
  ans <- tryCatch({
    setting <- ''
    if (cl %in% c('Ridge', 'Lasso') || grepl('^Enet', cl)) {
      a <- if (cl == 'Ridge') 0 else if (cl == 'Lasso') 1 else as.numeric(sub('.*alpha=([0-9.]+).*', '\\1', cl)); fit <- getcv(xx, a)
      ss <- lapply(newx, function(z) as.numeric(predict(fit, z, s = 'lambda.min', type = 'response'))); setting <- paste('glmnet 10-fold lambda.min', fit$lambda.min, 'alpha', a)
    } else if (cl == 'LDA') {
      fit <- lda(xx, yy); ss <- lapply(newx, function(z) predict(fit, z)$posterior[, '1']); setting <- 'MASS::lda defaults'
    } else if (cl == 'NaiveBayes') {
      fit <- naiveBayes(xx, yy); ss <- lapply(newx, function(z) predict(fit, z, type = 'raw')[, '1']); setting <- 'e1071::naiveBayes defaults'
    } else if (cl == 'SVM') {
      fit <- svm(xx, yy, probability = TRUE); ss <- lapply(newx, function(z) attr(predict(fit, z, probability = TRUE), 'probabilities')[, '1']); setting <- 'e1071 radial; probability of class 1, not hard class'
    } else if (cl == 'RF') {
      fit <- rfsrc(yy ~ ., data = data.frame(xx, yy), ntree = 1000, nodesize = 5, importance = TRUE, proximity = FALSE, forest = TRUE, nthread = 1); ss <- lapply(newx, function(z) predict(fit, as.data.frame(z), nthread = 1)$predicted[, '1']); setting <- 'rfsrc ntree=1000 nodesize=5'
    } else if (cl == 'GBM') {
      ff <- gbm(y ~ ., data = data.frame(xx, y), distribution = 'bernoulli', n.trees = 10000, interaction.depth = 3, n.minobsinnode = 10, shrinkage = .001, cv.folds = 10, n.cores = 1, verbose = FALSE)
      best <- which.min(ff$cv.error)
      fit <- gbm(y ~ ., data = data.frame(xx, y), distribution = 'bernoulli', n.trees = best, interaction.depth = 3, n.minobsinnode = 10, shrinkage = .001, n.cores = 1, verbose = FALSE)
      ss <- lapply(newx, function(z) predict(fit, as.data.frame(z), n.trees = best, type = 'response')); setting <- paste('gbm 10000 max depth3 minobs10 shrinkage .001 CV10; refit trees', best)
    } else if (cl == 'XGBoost') {
      folds <- caret::createFolds(y, k = 5, list = TRUE)
      its <- sapply(folds, function(k) { a <- xgb.DMatrix(xx[-k, , drop = FALSE], label = y[-k]); b <- xgb.DMatrix(xx[k, , drop = FALSE], label = y[k]); ff <- xgb.train(params = list(max_depth = 2, eta = 1, nthread = 1, objective = 'binary:logistic', eval_metric = 'logloss'), data = a, nrounds = 10, evals = list(test = b), verbose = 0); which.min(attr(ff, 'evaluation_log')$test_logloss) })
      nround <- as.integer(names(which.max(table(its))))
      fit <- xgb.train(params = list(max_depth = 2, eta = 1, nthread = 1, objective = 'binary:logistic'), data = xgb.DMatrix(xx, label = y), nrounds = nround, verbose = 0)
      ss <- lapply(newx, function(z) predict(fit, xgb.DMatrix(z))); setting <- paste('depth2 eta1 CV5 mode rounds', nround)
    } else if (cl == 'plsRglm') {
      fit <- plsRglm(y, as.data.frame(xx), nt = min(10, ncol(xx)), modele = 'pls-glm-logistic', sparse = FALSE, verbose = FALSE)
      ss <- lapply(newx, function(z) as.numeric(predict(fit, newdata = as.data.frame(z), type = 'response'))); setting <- 'plsRglm nt=min(10,p); sparse FALSE as sparse gave NA'
    } else stop(cl)
    stopifnot(all(is.finite(unlist(ss)))); scoreout(nm, ss, gs, setting); models[[nm]] <- fit; TRUE
  }, error = function(e) { cat(ts(), 'ERROR', nm, conditionMessage(e), '\n'); errors[[nm]] <<- conditionMessage(e); FALSE })
  saveRDS(models, file.path(out, 'results', 'fitted_models.rds'))
  writeLines(capture.output(str(errors)), file.path(logd, 'model_errors.txt'))
}
writeLines(capture.output(sessionInfo()), file.path(logd, 'sessionInfo.txt'))
cat(ts(), 'FINISHED', length(models), 'candidate models; errors:', length(errors), '\n')
cat('CHECK models==94:', length(models) == 94, ' preds==99*7:', length(preds) == 99 * 7, '\n')
