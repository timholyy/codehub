# TODO: Add comment
# 
# Author: xiaoyun
###############################################################################


plot.survfit.xiao <- function (x, conf.int, mark.time = TRUE, mark = 3, col = 1, lty = 1, 
		lwd = 1, cex = 1, log = FALSE, xscale = 1, yscale = 1, firstx = 0, 
		firsty = 1, xmax, ymin = 0, fun, xlab = "", ylab = "", xaxs = "S", 
		interval=NULL,#新添加的参数，控制x轴即时间的间隔,如果为NULL,则使用官方的用法
		...) 
{
	dotnames <- names(list(...))
	if (any(dotnames == "type")) 
		stop("The graphical argument 'type' is not allowed")
	if (inherits(x, "survfitms")) {
		x$surv <- 1 - x$prev
		if (is.matrix(x$surv)) 
			dimnames(x$surv) <- list(NULL, x$states)
		if (!is.null(x$lower)) {
			x$lower <- 1 - x$lower
			x$upper <- 1 - x$upper
		}
		if (missing(fun)) 
			fun <- "event"
	}
	if (missing(firsty) && !is.null(x$prev0)) 
		firsty <- 1 - x$prev0
	if (is.logical(log)) {
		ylog <- log
		xlog <- FALSE
		if (ylog) 
			logax <- "y"
		else logax <- ""
	}
	else {
		ylog <- (log == "y" || log == "xy")
		xlog <- (log == "x" || log == "xy")
		logax <- log
	}
	if (!missing(fun)) {
		if (is.character(fun)) {
			if (fun == "log" || fun == "logpct") 
				ylog <- TRUE
			if (fun == "cloglog") {
				xlog <- TRUE
				if (ylog) 
					logax <- "xy"
				else logax <- "x"
			}
		}
	}
	if (missing(xaxs) && (firstx != 0 || !missing(fun) || (missing(fun) && 
					inherits(x, "survfitms")))) 
		xaxs <- par("xaxs")
	ssurv <- as.matrix(x$surv)
	stime <- x$time
	if (!is.null(x$upper)) {
		supper <- as.matrix(x$upper)
		slower <- as.matrix(x$lower)
	}
	else {
		conf.int <- FALSE
		supper <- NULL
	}
	if (inherits(x, "survexp") || inherits(x, "survfit.coxph")) {
		if (missing(mark.time)) 
			mark.time <- FALSE
	}
	if (is.null(x$strata)) {
		nstrat <- 1
		stemp <- rep(1, length(x$time))
	}
	else {
		nstrat <- length(x$strata)
		stemp <- rep(1:nstrat, x$strata)
	}
	ncurve <- nstrat * ncol(ssurv)
	firsty <- matrix(firsty, nrow = nstrat, ncol = ncol(ssurv))
	if (!missing(xmax) && any(x$time > xmax)) {
		keepx <- keepy <- NULL
		tempn <- table(stemp)
		offset <- cumsum(c(0, tempn))
		for (i in 1:nstrat) {
			ttime <- stime[stemp == i]
			if (all(ttime <= xmax)) {
				keepx <- c(keepx, 1:tempn[i] + offset[i])
				keepy <- c(keepy, 1:tempn[i] + offset[i])
			}
			else {
				bad <- min((1:tempn[i])[ttime > xmax])
				if (bad == 1) {
					if (!is.na(firstx)) {
						keepy <- c(keepy, 1 + offset[i])
						ssurv[1 + offset[i], ] <- firsty[i, ]
					}
				}
				else keepy <- c(keepy, c(1:(bad - 1), bad - 1) + 
									offset[i])
				keepx <- c(keepx, (1:bad) + offset[i])
				stime[bad + offset[i]] <- xmax
				x$n.event[bad + offset[i]] <- 1
			}
		}
		stime <- stime[keepx]
		stemp <- stemp[keepx]
		x$n.event <- x$n.event[keepx]
		if (!is.null(x$n.censor)) 
			x$n.censor <- x$n.censor[keepx]
		ssurv <- ssurv[keepy, , drop = FALSE]
		if (!is.null(supper)) {
			supper <- supper[keepy, , drop = FALSE]
			slower <- slower[keepy, , drop = FALSE]
		}
	}
	stime <- stime/xscale
	if (!missing(fun)) {
		if (is.character(fun)) {
			tfun <- switch(fun, log = function(x) x, event = function(x) 1 - 
								x, cumhaz = function(x) -log(x), cloglog = function(x) log(-log(x)), 
					pct = function(x) x * 100, logpct = function(x) 100 * 
								x, identity = function(x) x, stop("Unrecognized function argument"))
		}
		else if (is.function(fun)) 
			tfun <- fun
		else stop("Invalid 'fun' argument")
		ssurv <- tfun(ssurv)
		if (!is.null(supper)) {
			supper <- tfun(supper)
			slower <- tfun(slower)
		}
		firsty <- tfun(firsty)
	}
	if (missing(firstx)) {
		if (!is.null(x$start.time)) 
			firstx <- x$start.time
		else {
			if (xlog) 
				firstx <- min(stime[stime > 0])
			else firstx <- min(0, stime)
		}
	}
	if (missing(conf.int)) 
		conf.int <- (ncurve == 1)
	if (is.logical(conf.int)) 
		plot.surv <- TRUE
	else {
		temp <- match.arg(conf.int, c("both", "only", "none"))
		if (is.na(temp)) 
			stop("invalid value for conf.int")
		if (temp == "none") 
			conf.int <- FALSE
		else conf.int <- TRUE
		if (temp == "only") 
			plot.surv <- FALSE
		else plot.surv <- TRUE
	}
	mark <- rep(mark, length.out = ncurve)
	mcol <- rep(col, length.out = ncurve)
	if (is.numeric(mark.time)) 
		mark.time <- sort(mark.time)
	if (conf.int) {
		if (length(lty) == 1 && is.numeric(lty)) 
			lty <- rep(c(lty, lty + 1, lty + 1), ncurve)
		else if (length(lty) <= ncurve) 
			lty <- rep(rep(lty, each = 3), length.out = (ncurve * 
								3))
		else lty <- rep(lty, length.out = ncurve * 3)
		if (length(col) <= ncurve) 
			col <- rep(rep(col, each = 3), length.out = 3 * ncurve)
		else col <- rep(col, length.out = 3 * ncurve)
		if (length(lwd) <= ncurve) 
			lwd <- rep(rep(lwd, each = 3), length.out = 3 * ncurve)
		else lwd <- rep(lwd, length.out = 3 * ncurve)
	}
	else {
		col <- rep(col, length.out = ncurve)
		lty <- rep(lty, length.out = ncurve)
		lwd <- rep(lwd, length.out = ncurve)
	}
	if (!missing(fun)) {
		ymin <- tfun(ymin)
	}
	if (xaxs == "S") {
		xaxs <- "i"
		tempx <- max(stime) * 1.04
	}
	else tempx <- max(stime)
	tempx <- c(firstx, tempx, firstx)
	if (ylog) {
		tempy <- range(ssurv[is.finite(ssurv) & ssurv > 0])
		if (tempy[2] == 1) 
			tempy[2] <- 0.99
		if (any(ssurv == 0)) {
			tempy[1] <- tempy[1] * 0.8
			ssurv[ssurv == 0] <- tempy[1]
			if (!is.null(supper)) {
				supper[supper == 0] <- tempy[1]
				slower[slower == 0] <- tempy[1]
			}
		}
		tempy <- c(tempy, firsty)
	}
	else tempy <- range(ssurv, firsty, finite = TRUE, na.rm = TRUE)
	if (missing(fun)) {
		tempx <- c(tempx, firstx)
		tempy <- c(tempy, ymin)
	}
	if(is.null(interval)){
		plot(range(tempx, finite = TRUE, na.rm = TRUE), range(tempy, finite = TRUE, na.rm = TRUE) * yscale, type = "n", log = logax, 
				xlab = xlab, ylab = ylab, xaxs = xaxs, ...)
		t.results <- invisible(list(x = xend, y = yend))
	}else{
		#此处修改其中的x轴
		t.x <- range(tempx, finite = TRUE, na.rm = TRUE)
		t.interval <- seq(t.x[1], t.x[2], by=interval)
		# STEP: 开始绘制No. at Risk，只有提供了interval才绘制
		# ref: 
		#############################
		temp <- summary(x);
		temp1 <- data.frame(time=temp$time, n.risk=temp$n.risk, survival=temp$surv, lower=temp$lower, upper=temp$upper, strata=gsub("^stra=", "", temp$strata))
		temp2 <- by(temp1, temp1$strata, function(x) x[,-dim(x)[2]])
		#添加0时刻，其生存率与95% CI没有意义
		temp3 <- mapply(function(x,y){rbind(c(0, y), x)}, temp2, temp$n, SIMPLIFY=FALSE);
		#针对每一个interval，获得其对应的n.risk
		temp4 <- sapply(temp3, function(x){
					sapply(t.interval*xscale, function(y) x$n.risk[max(which(x[,1]<=y))])
				})
		#按interval返回的生存率与CI
		t.results <-  lapply(temp3, function(x){
					temp <- sapply(t.interval*xscale, function(y) x[max(which(x[,1]<=y)), c("survival", "lower", "upper"), drop=FALSE]);
					#去掉0时刻
					temp1 <- t(temp)[-1,]
					rownames(temp1) <- t.interval[-1]
					storage.mode(temp1) <- "numeric"
					return(round(temp1,digits=2))
				})
		
		#最下面前3行用于显示基础信息，后面用于显示no of risk
		par(mar=c(5+dim(temp4)[2],6,3,1))
		
		#先订好坐标空间大小，先不画坐标轴
		plot(t.x, range(tempy, finite = TRUE, na.rm = TRUE) * yscale, type = "n", log = logax, 
				xlab = xlab, ylab = ylab, xaxt = "n", ...)
		
		axis(1, t.interval,  t.interval)
		
		#开始画No at Risk
		mtext("No. at Risk", side=1, line=4, at=par("usr")[1]*4)
		for(i in 1:dim(temp4)[2])
		{
			mtext(colnames(temp4)[i], side=1, line=4+i, at=par("usr")[1]*4)
			mtext(temp4[, i], side=1, line=4+i, at=t.interval)
		}
		
		
		par(mar=c(5,4,4,1))
	}

	
	
	if (yscale != 1) {
		if (ylog) 
			par(usr = par("usr") - c(0, 0, log10(yscale), log10(yscale)))
		else par(usr = par("usr")/c(1, 1, yscale, yscale))
	}
	dostep <- function(x, y) {
		if (is.na(x[1] + y[1])) {
			x <- x[-1]
			y <- y[-1]
		}
		n <- length(x)
		if (n == 1) 
			list(x = x, y = y)
		else if (n == 2) 
			list(x = x[c(1, 2, 2)], y = y[c(1, 1, 2)])
		else {
			dupy <- c(!duplicated(y)[-n], TRUE)
			n2 <- sum(dupy)
			xrep <- rep(x[dupy], c(1, rep(2, n2 - 1)))
			yrep <- rep(y[dupy], c(rep(2, n2 - 1), 1))
			list(x = xrep, y = yrep)
		}
	}
	drawmark <- function(x, y, mark.time, censor, cex, ...) {
		if (!is.numeric(mark.time)) {
			xx <- x[censor]
			yy <- y[censor]
		}
		else {
			xx <- mark.time
			yy <- approx(x, y, xx, method = "constant", f = 0)$y
		}
		points(xx, yy, cex = cex, ...)
	}
	plot.surv <- TRUE
	type <- "s"
	c1 <- 1
	c2 <- 1
	xend <- yend <- double(ncurve)
	for (i in unique(stemp)) {
		who <- which(stemp == i)
		censor <- if (is.null(x$n.censor)) 
					(x$n.event[who] == 0)
				else (x$n.censor[who] > 0)
		xx <- c(firstx, stime[who])
		censor <- c(FALSE, censor)
		for (j in 1:ncol(ssurv)) {
			yy <- c(firsty[i, j], ssurv[who, j])
			if (plot.surv) {
				if (type == "s") 
					lines(dostep(xx, yy), lty = lty[c2], col = col[c2], 
							lwd = lwd[c2])
				else lines(xx, yy, type = type, lty = lty[c2], 
							col = col[c2], lwd = lwd[c2])
				if (is.numeric(mark.time) || mark.time) 
					drawmark(xx, yy, mark.time, censor, pch = mark[c1], 
							col = mcol[c1], cex = cex)
			}
			xend[c1] <- max(xx)
			yend[c1] <- yy[length(yy)]
			c1 <- c1 + 1
			c2 <- c2 + 1
			if (conf.int) {
				if (type == "s") {
					lines(dostep(xx, c(firsty[i, j], slower[who, 
													j])), lty = lty[c2], col = col[c2], lwd = lwd[c2])
					c2 <- c2 + 1
					lines(dostep(xx, c(firsty[i, j], supper[who, 
													j])), lty = lty[c2], col = col[c2], lwd = lwd[c2])
					c2 <- c2 + 1
				}
				else {
					lines(xx, c(firsty[i, j], slower[who, j]), 
							lty = lty[c2], col = col[c2], lwd = lwd[c2], 
							type = type)
					c2 <- c2 + 1
					lines(xx, c(firsty[i, j], supper[who, j]), 
							lty = lty[c2], col = col[c2], lwd = lwd[c2], 
							type = type)
					c2 <- c2 + 1
				}
			}
		}
	}
	#invisible(list(x = xend, y = yend))
	return(t.results)
}

