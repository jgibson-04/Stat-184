# Reproduce the study from the original CSVs.
dir.create("results",showWarnings=FALSE)
epa <- read.csv("data/annual_conc_by_monitor_2022.csv", check.names=FALSE)
cdc <- read.csv("data/cdc_brfss_2022.csv", check.names=FALSE, fileEncoding="UTF-8")
print(dim(epa)); print(dim(cdc)); str(epa); str(cdc)

# Retain comparable annual summaries, including exceptional events.
p <- subset(epa, `Parameter Code` == 88101)
n_pm <- nrow(p)
p <- subset(p, `Pollutant Standard` == "PM25 Annual 2012")
n_annual <- nrow(p)
p <- subset(p, `State Name` %in% state.name & Year == 2022)
n_states <- nrow(p)
p <- subset(p, `Event Type` %in% c("No Events","Events Included"))
n_events <- nrow(p)
p <- subset(p, `Completeness Indicator` == "Y")

keys <- c("State Name","County Code","Site Num","POC")
stopifnot(!anyNA(p[c(keys,"Arithmetic Mean")]),
          !anyDuplicated(p[keys]), all(p[["Arithmetic Mean"]] >= 0),
          all(p[["Units of Measure"]] == "Micrograms/cubic meter (LC)"),
          all(p[["Metric Used"]] == "Quarterly Means of Daily Means"))

# Mean across instruments at each physical site (county/site nested in state).
p$site <- with(p,paste(`County Code`,`Site Num`,sep="-"))
site <- aggregate(p[["Arithmetic Mean"]],list(state=p[["State Name"]],site=p$site),mean)
names(site)[3] <- "pm25"
a <- aggregate(pm25 ~ state, data=site, FUN=mean)
count <- aggregate(pm25 ~ state, data=site, FUN=length)
names(count)[2] <- "sites"
a <- merge(a,count,by="state")
a$year <- 2022L

# CDC already supplies survey-weighted estimates. Do not reweight individuals.
b <- cdc[cdc$State %in% state.abb,]
b <- data.frame(state=state.name[match(b$State,state.abb)],year=2022L,
                abbr=b$State,asthma=b[["Prevalence (Percent)"]],
                asthma_se=b[["Standard Error"]])
stopifnot(!anyNA(b),!anyDuplicated(b[c("state","year")]),
          all(b$asthma>=0 & b$asthma<=100),all(b$asthma_se>0),
          !anyDuplicated(a[c("state","year")]),setequal(a$state,b$state))

states <- merge(a,b,by=c("state","year"),all=TRUE)
stopifnot(nrow(states)==50,!anyNA(states))
audit <- data.frame(stage=c("EPA raw","PM2.5","Annual 2012","50 states","All events","Complete","Distinct sites","EPA states","CDC raw","CDC states","Joined"),
 rows=c(nrow(epa),n_pm,n_annual,n_states,n_events,nrow(p),nrow(site),nrow(a),nrow(cdc),nrow(b),nrow(states)))
print(audit)

summ <- function(x)c(min=min(x),median=median(x),mean=mean(x),sd=sd(x),max=max(x))
print(rbind(PM25=summ(states$pm25),Asthma=summ(states$asthma)))
fit <- lm(asthma ~ pm25,data=states)
print(summary(fit));print(confint(fit))
states$fitted <- fitted(fit);states$residual <- residuals(fit);states$cook <- cooks.distance(fit)
print(c(r=cor(states$pm25,states$asthma),RMSE=sqrt(mean(states$residual^2))))
i <- which.max(states$cook)

print(states[order(-states$cook),][1:6,])
print(summary(lm(asthma ~ pm25,data=states[-i,])))
write.csv(a,"results/epa_state_summary.csv",row.names=FALSE)
write.csv(states,"results/joined_states.csv",row.names=FALSE)
write.csv(p,"results/epa_eligible_monitor_rows.csv",row.names=FALSE)
write.csv(audit,"results/audit.csv",row.names=FALSE)
writeLines(capture.output(summary(fit)),"results/model_summary.txt")

# Base-R figures
blue <- "#21687e"; orange <- "#b65a26"
style <- function() par(mar=c(4.2,4.2,0.8,0.8),las=1,cex=.9)
png("results/distributions.png",width=6.8,height=2.5,units="in",res=180)
par(mfrow=c(1,2));style()
hist(states$pm25,breaks=8,col=blue,border="white",main="",xlab="PM2.5 (ug/m3)",ylab="States")
hist(states$asthma,breaks=8,col=blue,border="white",main="",xlab="Current asthma (%)",ylab="States")
dev.off()
png("results/relationship.png",width=6.8,height=3.3,units="in",res=180)
style()
plot(states$pm25,states$asthma,pch=19,col=blue,xlab="Mean annual monitor PM2.5 (ug/m3)",ylab="Adult current asthma (%)")
abline(fit,col=orange,lwd=2)
j <- unique(c(which.min(states$pm25),which.max(states$pm25),which.min(states$asthma),which.max(states$asthma),i))
text(states$pm25[j],states$asthma[j],states$abbr[j],pos=ifelse(j==which.max(states$pm25),2,4),cex=.8)
dev.off()
png("results/diagnostics.png",width=6.8,height=2.55,units="in",res=180)
par(mfrow=c(1,2));style()
plot(states$fitted,states$residual,pch=19,col=blue,xlab="Fitted asthma (%)",ylab="Residual (pp)")
abline(h=0,lty=2,col="gray50")
qqnorm(states$residual,pch=19,col=blue,main="",xlab="Normal quantiles",ylab="Residual quantiles (pp)")
qqline(states$residual,col=orange,lwd=2)
dev.off()
