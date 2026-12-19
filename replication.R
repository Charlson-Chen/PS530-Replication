# PS 530 | Table 1 replication and Taiwan recognition extension
# Run: Rscript replication.R /path/to/dragon_fruits.dta [output_directory]

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)
out <- if (length(args) >= 2L) args[2] else "results"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_table <- function(data, file) {
  write.csv(data, file.path(out, file), row.names = FALSE)
}

raw <- as.data.frame(haven::read_dta(args[1]))
d <- subset(raw, time >= 2000 & time <= 2012)
d$rid <- as.integer(d$rid)
stopifnot(!anyDuplicated(d[c("rid", "time")]))
x <- c("LINLINECHN", "Lunsc", "Ltaiwanr", "Ltrade_con_ln", "D99petroleum",
       "LDebtGDP", "Lpolity2", "LIconcor", "Lgdppc_con_ln", "Lpopulation_ln",
       "disaster_ln", "Lenglish")
within_x <- setdiff(x, c("D99petroleum", "Lenglish"))
outcomes <- c("ODA" = "OFa_oda_ln", "OOF/vague" = "OFa_oofv_ln")
save_table(data.frame(variable = names(d), missing = colSums(is.na(d))),
           "missing.csv")

# Stata regress vce(cluster): aggregate scores by country and apply CR1.
# lm includes the fixed effect dummies in k, as regress does.
estimate <- function(f, data, terms) {
  model <- lm(f, data, na.action = na.fail)
  b <- coef(model)
  X <- model.matrix(model)[, !is.na(b), drop = FALSE]
  n <- nrow(X)
  k <- ncol(X)
  g <- length(unique(data$rid))
  scores <- rowsum(X * residuals(model), data$rid)
  bread <- solve(crossprod(X))
  V <- (g / (g - 1)) * ((n - 1) / (n - k)) *
    bread %*% crossprod(scores) %*% bread
  se <- sqrt(diag(V))[terms]
  b <- b[terms]
  critical <- qt(.975, g - 1)
  data.frame(term = terms, b, se, p = 2 * pt(-abs(b / se), g - 1),
             lo = b - critical * se, hi = b + critical * se,
             n, g, r2 = summary(model)$r.squared, row.names = NULL)
}

# Residuals are predicted on any row with observed DAC and RHS variables.
dac_residual <- function(data, controls, years = TRUE) {
  rhs <- c(controls, if (years) "factor(time)")
  f <- reformulate(rhs, "Ldac_con_ln")
  aux <- lm(f, data, na.action = na.exclude)
  data$dac_resid <- data$Ldac_con_ln - predict(aux, newdata = data)
  data
}
d <- dac_residual(d, x)
vars <- c(x, "dac_resid", unname(outcomes))
common <- d[complete.cases(d[vars]), ]
stopifnot(nrow(common) == 644L, length(unique(common$rid)) == 50L)
for (outcome in outcomes) {
  stopifnot(identical(complete.cases(d[c(x, "dac_resid", outcome)]),
                      complete.cases(d[vars])))
}
key <- c("Ltaiwanr", "LINLINECHN", "D99petroleum", "dac_resid")
main <- sensitivity <- list()
for (name in names(outcomes)) {
  outcome <- outcomes[[name]]
  main[[name]] <- data.frame(outcome = name, estimate(
    reformulate(c(x, "dac_resid", "factor(time)"), outcome), common, c(x, "dac_resid")))
  no_year <- dac_residual(common, x, years = FALSE)
  sensitivity[[name]] <- data.frame(outcome = name, estimate(
    reformulate(c(x, "dac_resid"), outcome), no_year, key))
}
save_table(do.call(rbind, main), "table1.csv")

# Dreher et al. (2018), Table 1, columns (2) and (3), in printed order.
labels <- c("UNGA voting alignment", "UNSC member", "Taiwan recognition",
            "Trade with China (log)", "Oil producer, 1999", "Debt/GDP",
            "Polity", "Control of corruption", "GDP per capita (log)",
            "Population (log)", "Affected by disasters (log)", "English language",
            "DAC finance residual")
oda_b <- c(4.958,-3,-8.836,.603,-.417,-.004,.077,-.261,-1.876,-.319,.013,3.927,.465)
oda_p <- c(.123,.007,0,.120,.810,.572,.427,.757,.029,.535,.842,.001,.045)
oof_b <- c(4.371,-.810,-3.912,.688,3.610,-.017,.028,-2.375,-2.318,-.597,.023,3.076,.285)
oof_p <- c(.139,.540,0,.014,.007,0,.690,.008,.001,.153,.728,0,.048)
table_column <- function(b, p, r2, countries, rows) {
  pv <- ifelse(round(p, 3) == 0, "<.001", sub("^0", "", sprintf("%.3f", p)))
  cells <- paste0(sub("^-", "−", sprintf("%.3f", b)), "\n(", pv, ")")
  c(cells, "No", "Yes", sub("^0", "", r2), countries, rows)
}
replicated <- function(z) {
  table_column(z$b, z$p, sprintf("%.3f", z$r2[1]), z$g[1], z$n[1])
}
table_b <- data.frame(
  Variable = c(labels, "Country fixed effects", "Year fixed effects", "R²",
               "Recipients", "Recipient-years"),
  "ODA (Original)" = table_column(oda_b, oda_p, ".27", 50, 644),
  "ODA (Replication)" = replicated(main[["ODA"]]),
  "OOF/vague (Original)" = table_column(oof_b, oof_p, ".20", 50, 644),
  "OOF/vague (Replication)" = replicated(main[["OOF/vague"]]),
  check.names = FALSE
)
save_table(table_b, "table_b.csv")
save_table(do.call(rbind, sensitivity), "without_years.csv")

# Inspect the authors' prepared outcomes against the corresponding raw USD.
for (outcome in outcomes) {
  original <- common[[sub("_ln$", "", outcome)]]
  prepared <- common[[outcome]]
  cat(outcome, "zero dollars:", sum(original == 0),
      "max absolute log(1+x) discrepancy:", max(abs(prepared - log1p(original))),
      "max absolute log(x) discrepancy at x>0:",
      max(abs(prepared[original > 0] - log(original[original > 0]))), "\n")
}
groups <- split(common, common$Ltaiwanr)
describe <- function(g) {
  data.frame(recognition=g$Ltaiwanr[1], positive_mean=mean(g$OFa_oda_ln[g$OFa_oda>0]),rows = nrow(g), countries = length(unique(g$rid)),
             mean_log = mean(g$OFa_oda_ln), median_log = median(g$OFa_oda_ln),
             positive = mean(g$OFa_oda > 0),
             mean_usd = mean(g$OFa_oda), median_usd = median(g$OFa_oda))
}
save_table(do.call(rbind, lapply(groups, describe)), "groups.csv")
save_table(unique(common[c("recipient_iso3", "recipient_condensed", "Ltaiwanr")]), "countries.csv")

by_country <- split(common, common$rid)
switchers <- Filter(function(rows) length(unique(rows$Ltaiwanr)) > 1, by_country)
switch_table <- do.call(rbind, lapply(switchers, function(rows) {
  rows <- rows[order(rows$time), ]
  changes <- which(diff(rows$Ltaiwanr) != 0) + 1
  data.frame(country = rows$recipient_condensed[1], first = rows$time[1],
             last = tail(rows$time, 1), new_year = rows$time[changes],
             new_status = rows$Ltaiwanr[changes],
             n_recognizes = sum(rows$Ltaiwanr == 1),
             n_other = sum(rows$Ltaiwanr == 0))
}))
save_table(switch_table, "switchers.csv")

oda <- outcomes[["ODA"]]
taiwan <- "Ltaiwanr"
# Extension holds the Table 1 sample and DAC residual fixed across models.
within_f <- reformulate(c(within_x, "dac_resid", "factor(time)", "factor(rid)"), oda)
extension <- rbind(
  data.frame(model = "Unadjusted", estimate(reformulate(taiwan, oda), common, taiwan)),
  data.frame(model = "Year FE(Table 1)", main[["ODA"]][main[["ODA"]]$term == taiwan, -1]),
  data.frame(model = "Country + year FE", estimate(within_f, common, taiwan))
)
# Table D reports the four switchers. Each omission removes all years for one recipient.
leave_one <- lapply(switchers, function(rows) {
  data.frame(model = paste("Omit", rows$recipient_condensed[1]),
             estimate(within_f, subset(common, rid != rows$rid[1]), taiwan))
})
save_table(extension, "oda_models.csv")
save_table(do.call(rbind, leave_one), "leave_one_out.csv")

png(file.path(out, "oda_distribution.png"), width = 1350, height = 650, res = 195)
par(mar = c(3.8, 4.6, .5, .5), las = 1)
oda_groups <- lapply(groups, function(group) group$OFa_oda_ln)
plot(NA_real_, NA_real_, type = "n", xlim = range(common$OFa_oda_ln),
     ylim = c(.5, 2.5), xlab = "Recorded log ODA commitment",
     ylab = "", yaxt = "n")
axis(2, at = 1:2, labels = c("No", "Yes"))
boxplot(oda_groups, horizontal = TRUE, add = TRUE, axes = FALSE,
        outline = FALSE, col = "#dce8f0", border = "#315979")
set.seed(530)
points(common$OFa_oda_ln, common$Ltaiwanr + 1 + runif(nrow(common), -.18, .18),
       pch = 16, cex = .52, col = adjustcolor("#133b5c", .27))
mtext("Recognized Taiwan, prior year", side = 2, line = 3, las = 0)
dev.off()

estimates <- rbind(extension, do.call(rbind, leave_one))
y <- rev(seq_len(nrow(estimates)))
png(file.path(out, "oda_estimates.png"), width = 1350, height = 820, res = 195)
par(mar = c(4.8, 11.2, .5, .9), las = 1)
plot(estimates$b, y, xlim = range(c(0, estimates$lo, estimates$hi)),
     ylim = c(.5, max(y) + .5), yaxt = "n", xlab = "Taiwan recognition coefficient (log units)",
     ylab = "", type = "n", bty = "n")
abline(v = 0, col = "gray55", lty = 2)
axis(2, at = y, labels = estimates$model, tick = FALSE, cex.axis = .8)
segments(estimates$lo, y, estimates$hi, y, col = "#315979", lwd = 2)
points(estimates$b, y, pch = 19, col = "#133b5c")
dev.off()

common$gap <- common$OFa_oda_ln-common$OFa_oofv_ln
yr <- "factor(time)"
specs <- list(Only=taiwan,Year=c(taiwan,yr),
 Economic=c(taiwan,yr,"Ltrade_con_ln","D99petroleum","LDebtGDP","Lgdppc_con_ln","Lpopulation_ln"),
 Residual=c(x,yr,"dac_resid"))
fits <- do.call(rbind,lapply(c(outcomes,"gap"),function(v)
 do.call(rbind,lapply(names(specs),function(s)
 data.frame(y=v,spec=s,estimate(reformulate(specs[[s]],v),common,taiwan))))))
save_table(fits,"specifications.csv")

# Table C: compare the same ODA sample across the five specifications.
oda_specs <- subset(fits, y == oda & term == taiwan)
oda_specs <- oda_specs[match(c("Only", "Year", "Economic", "Residual"), oda_specs$spec), ]
no_year_oda <- subset(sensitivity[["ODA"]], term == taiwan)
stopifnot(nrow(no_year_oda) == 1L, all(c(oda_specs$n, no_year_oda$n) == nrow(common)))
table_c <- data.frame(
  Model = sprintf("(%d)", 1:5),
  Specification = c("No controls", "Year fixed effects",
                    "Year fixed effects and economic controls",
                    "Original specification (Dreher et al. 2018)",
                    "Original specification without year fixed effects"),
  "Taiwan coefficient" = c(oda_specs$b, no_year_oda$b),
  check.names = FALSE
)
save_table(table_c, "table_c.csv")
# Figure D compares all 50 omissions with the full-sample two-way fixed-effects estimate.
inf <- do.call(rbind,lapply(by_country,function(z)
 data.frame(country=z$recipient_condensed[1],switch=length(unique(z$Ltaiwanr))>1,
 estimate(within_f,common[common$rid!=z$rid[1],],taiwan))))
inf$change <- inf$b-extension$b[3]
inf <- inf[order(-abs(inf$change)),]
save_table(inf,"all_omissions.csv")
tr <- common[common$rid %in% as.integer(names(switchers)),c("recipient_condensed","time","Ltaiwanr",oda)]
save_table(tr,"trajectories.csv")
capture.output(sessionInfo(),file=file.path(out,"session.txt"))
png(file.path(out,"paths.png"),width=1500,height=890,res=200)
par(mfrow=c(2,2),mar=c(2,2.2,1.8,.6),mgp=c(1.2,.3,0),tcl=-.2,las=1,cex=.93)
for (z in switchers){
 z <- z[order(z$time),]; t0 <- min(z$time[z$Ltaiwanr==0])
 plot(2000:2012,rep(0,13),type="n",axes=FALSE,xlab="",ylab="",ylim=c(0,24))
 abline(h=c(0,10,20),col="grey88")
 abline(v=t0,col="#b34e24",lty=2,lwd=2)
 axis(1,at=seq(2000,2012,4));axis(2,at=c(0,10,20))
 lines(2000:2012,z$OFa_oda_ln[match(2000:2012,z$time)],col="#174665",lwd=2)
 points(z$time,z$OFa_oda_ln,pch=19,col=ifelse(z$Ltaiwanr==1,"#b34e24","#174665"))
 title(paste(z$recipient_condensed[1],t0,sep="  /  "),cex.main=1)
}
dev.off()
png(file.path(out,"influence.png"),width=1500,height=580,res=200)
par(mar=c(3.7,5.6,.4,.6),las=1,mgp=c(2.2,.6,0))
plot(c(-8.3,-4.3),c(0,5),type="n",axes=FALSE,xlab="Recognition coefficient after omitting one recipient",ylab="")
axis(1,at=-8:-5)
a <- inf[inf$switch,]; h <- inf[!inf$switch,]
axis(2,at=1:5,labels=c("Others",rev(a$country)),tick=FALSE,cex.axis=.8)
abline(h=1:5,col="grey90"); abline(v=extension$b[3],lty=2,col="grey30")
points(a$b,5:2,pch=19,col="#b34e24")
points(h$b,1+rep(c(0,.18,-.18,.36,-.36),length.out=nrow(h)),pch=16,cex=.65,col="#17466599")
dev.off()
stopifnot(nrow(inf)==50,sum(inf$switch)==4)
print(subset(tr,Ltaiwanr==1 & OFa_oda_ln>0))
# D.7 uses a different auxiliary projection. Check its slope separately.
d7 <- dac_residual(d,within_x)
d7 <- d7[complete.cases(d7[c(within_x,"dac_resid",oda)]),]
save_table(data.frame(n=nrow(d7),b=coef(lm(within_f,d7))[taiwan]),"D7_slope.csv")
# Ltaiwanr already measures prior-year recognition. Match exact calendar years.
id <- function(r,t) paste(r,t,sep="_")
keys <- id(raw$rid,raw$time)
stopifnot(!anyDuplicated(keys))
lags <- c(1,3,5)
for(k in lags) common[[paste0("L",k)]] <- raw$Ltaiwanr[match(id(common$rid,common$time-k+1),keys)]
stopifnot(all(common$L1==common$Ltaiwanr))
res <- list()
for (s in c("common","available")) for(k in lags){
 a <- common
 a$Ltaiwanr <- a[[paste0("L",k)]]
 a <- a[!is.na(a$Ltaiwanr) & (s=="available" | complete.cases(a[paste0("L",lags)])),]
 a <- dac_residual(a,x)
 sw <- names(Filter(function(v)length(unique(v))>1,split(a$Ltaiwanr,a$recipient_condensed)))
 for(fe in c(FALSE,TRUE)) for(y in names(outcomes)){
 rhs <- c(if(fe) within_x else x,"dac_resid","factor(time)",if(fe)"factor(rid)")
 m <- estimate(reformulate(rhs,outcomes[[y]]),a,"Ltaiwanr")
 res[[length(res)+1]] <- data.frame(sample=s,lag=k,recipient_FE=fe,outcome=y,m,first=min(a$time),last=max(a$time),switchers=length(sw),names_switching=paste(sw,collapse=" / "))
 }
}
r <- do.call(rbind,res)
stopifnot(abs(r$b[13]+8.836469)<1e-5,abs(r$b[15]+5.630661)<1e-5)
save_table(r,"lag_results.csv")
print(transform(r,b=round(b,3),lo=round(lo,2),hi=round(hi,2))[,c(1:4,6,9:12,16)],row.names=FALSE)
print(unique(r$names_switching))

# Which recipient-years enter the ODA coefficient? Residualize recognition
# on every other regressor in the recipient and year fixed-effects model.
other_terms <- setdiff(attr(terms(within_f), "term.labels"), taiwan)
aux_z <- lm(reformulate(other_terms, taiwan), common, na.action = na.fail)
e <- residuals(aux_z)
w <- e / sum(e^2)
twfe <- data.frame(iso3 = common$recipient_iso3, year = common$time,
                   recognition = common[[taiwan]],
                   switcher = common$rid %in% names(switchers),
                   weight = w, contribution = w * common[[oda]])
stopifnot(abs(sum(twfe$contribution) - extension$b[3]) < 1e-8,
          abs(sum(w * twfe$recognition) - 1) < 1e-8)
save_table(twfe, "twfe_weights.csv")

# Section 9: count negative weights among recipient-years with prior recognition.
recognized <- subset(twfe, recognition == 1)
weight_summary <- data.frame(recognition_years = nrow(recognized),
                             negative_weights = sum(recognized$weight < 0))
save_table(weight_summary, "twfe_summary.csv")
