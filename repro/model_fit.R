select_context <- function(species,context) split(seq_along(context),paste(species,context))
select_grid <- function(g,target,source,counts) {
  test <- target[counts[target]>0]
  train <- source[counts[source]>0]
  stopifnot(length(test)>1,length(train)>0,!any(test %in% train))
  cross <- which.min(g[,train,drop=FALSE] %*% counts[train])
  weighted <- sweep(g[,test,drop=FALSE],2,counts[test],"*")
  within <- max.col(t(weighted-rowSums(weighted)),ties.method="first")
  list(test=test,cross=rep(cross,length(test)),within=within)
}
loss <- function(g,sel) g[cbind(sel$cross,sel$test)]-g[cbind(sel$within,sel$test)]
resample_counts <- function(indices,n) tabulate(unlist(lapply(indices,function(idx) idx[sample.int(length(idx),length(idx),replace=TRUE)])),nbins=n)
compare_models <- function(tracks,scenario,B=0,df_reference=NULL) {
  s <- if(scenario=="strict") "primary" else scenario
  tracks <- Filter(function(z) !is.null(z$grids[[s]]) && (scenario!="strict" || z$info$strict),tracks)
  df_ids <- rows(lapply(tracks,"[[","info"))
  groups <- select_context(df_ids$species,df_ids$context)
  strata <- split(seq_along(tracks),paste(df_ids$species,df_ids$context,df_ids$study))
  grid <- simplify2array(lapply(tracks,function(z) z$grids[[s]]))
  n <- length(tracks)
  boot <- replicate(B,resample_counts(strata,n),simplify=FALSE)
  if(B) saveRDS(boot,file.path(dest,"bootstrap_counts.rds"))
  results <- list()
  intervals <- list()
  for(model in c("filter","delay","link")) for(target in groups) {
    if(s=="later_bouts" && df_ids$context[target[1]]=="solo") next
    source <- which(df_ids$species==df_ids$species[target[1]] & df_ids$context!=df_ids$context[target[1]])
    g <- grid[,model,"position",]
    v <- grid[,model,"vector",]
    sel <- select_grid(g,target,source,rep(1,n))
    unit <- if(model=="filter") 0.01 else 0.02
    df_score <- df_ids[target,c("id","species","context","study")]
    df_score$scenario <- scenario
    df_score$model <- model
    df_score$cross <- (sel$cross-1)*unit
    df_score$within <- (sel$within-1)*unit
    df_score$pos <- g[cbind(sel$cross,target)]
    df_score$pos_loo <- g[cbind(sel$within,target)]
    df_score$vector <- v[cbind(sel$cross,target)]
    df_score$vector_loo <- v[cbind(sel$within,target)]
    df_score$pos_loss <- loss(g,sel)
    df_score$vector_loss <- loss(v,sel)
    if(s=="half_rate" && model=="filter") {
      w <- df_reference$cross[match(df_score$id,df_reference$id)]
      df_score$matched_lambda <- 1-(1-w)^2
    } else df_score$matched_lambda <- NA_real_
    results[[length(results)+1]] <- df_score
    if(B) {
      draws <- vapply(boot,function(counts) {
        z <- select_grid(g,target,source,counts)
        times <- counts[z$test]
        c(median(rep(loss(g,z),times)),median(rep(loss(v,z),times)))
      },numeric(2))
      intervals[[length(intervals)+1]] <- data.frame(species=df_score$species[1],context=df_score$context[1],model,metric=c("position","vector"),n=nrow(df_score),estimate=c(median(df_score$pos_loss),median(df_score$vector_loss)),lower=apply(draws,1,quantile,0.025),upper=apply(draws,1,quantile,0.975),B=B)
    }
  }
  if(B) write_table(rows(intervals),"transfer_intervals")
  rows(results)
}
fit_models <- function(cache,files,B) {
  z <- readRDS(cache)
  stopifnot(identical(unname(z$hashes),unname(tools::md5sum(c(files,file.path(dirname(dirname(dirname(files[1]))),"data_raw/ant-termite/body-length.txt"),"source.R","grid.cpp","build.R","lengths.R")))))
  df_meta <- rows(lapply(z$tracks,"[[","info"))
  write_table(df_meta,"recordings")
  write_table(z$alt,"pair_lengths")
  write_table(data.frame(input=basename(names(z$hashes)),md5=unname(z$hashes)),"inputs")
  set.seed(261226)
  df_primary <- compare_models(z$tracks,"primary",B)
  df_more <- rows(lapply(c("strict","pair_lengths",scenarios[-1]),function(s) compare_models(z$tracks,s,df_reference=subset(df_primary,model=="filter"))))
  df_scores <- rbind(df_primary,df_more)
  write_table(df_scores,"scores")
  keys <- c("scenario","species","context","model")
  measures <- c("cross","pos","vector","pos_loss","vector_loss")
  summarize <- function(keys) merge(aggregate(df_scores[measures],df_scores[keys],median),aggregate(list(n=df_scores$id),df_scores[keys],length))
  write_table(summarize(keys),"medians")
  write_table(summarize(c(keys,"study")),"by_study")
  df_primary
}

