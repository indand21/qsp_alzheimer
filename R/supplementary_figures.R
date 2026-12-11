# Manuscript Figures 1 and 3 and Additional file 1 Figures S1 to S3.
# Each function writes one PNG into `directory`; make_figures.R calls them all.
fig_ink <- "#1f1f1f"; fig_muted <- "#6f6f6f"; fig_grid <- "#e7e7e7"
fig_blue <- "#257de0"; fig_orange <- "#f47230"
fig_ramp <- c("#84b9f3", "#257de0", "#0f4a96")  # brain transfer 0, 0.5, 1

# ------------------------------------------------------------------ Figure 1
plot_model_structure <- function(directory) {
  png(file.path(directory, "figure1_model_structure.png"), width=2100, height=1180, res=210)
  on.exit(dev.off())
  par(mar=c(0.2, 0.2, 0.2, 0.2), family="sans")
  plot.new(); plot.window(xlim=c(0, 100), ylim=c(0, 60), xaxs="i", yaxs="i")
  node <- function(x0, x1, yc, title, sub=NULL, fill="#eef4fc", border=fig_ink, h=8.4) {
    rect(x0, yc - h/2, x1, yc + h/2, col=fill, border=border, lwd=1.3)
    if (is.null(sub)) {
      text((x0 + x1)/2, yc, title, cex=0.80, font=2, col=fig_ink)
    } else {
      extra <- if (is.character(title)) 0.9*(length(strsplit(title, "\n")[[1]]) - 1) else 0
      text((x0 + x1)/2, yc + 1.5 + extra, title, cex=0.80, font=2, col=fig_ink)
      text((x0 + x1)/2, yc - 1.9 - extra, sub, cex=0.64, col=fig_muted)
    }
  }
  link <- function(x0, y0, x1, y1, col=fig_ink, lty=1, lwd=1.6) {
    arrows(x0, y0, x1, y1, length=0.07, angle=22, col=col, lty=lty, lwd=lwd)
  }
  # Column headings
  text(c(8, 40), 58, c("Treatment", "Modeled disease states"), cex=0.78, font=2, col=fig_muted)
  text(84.5, 58, "Clinical mapping", cex=0.78, font=2, col=fig_muted)
  drug_fill <- "#ffffff"
  # Amyloid lane
  node(1, 15, 49, "Donanemab or\nlecanemab", "plaque removal", fill=drug_fill, h=9.8)
  node(20, 38, 49, "Amyloid plaque P", "activates microglia;\ndrives tau production", h=8.8)
  link(15, 49, 20, 49)
  link(38, 49, 69, 49)
  text(66.6, 50.4, expression(w[P]), cex=0.85, col=fig_ink)
  # Tau lane
  node(1, 15, 31, "Etalanetug", "anti-tau activity E(t)", fill=drug_fill)
  node(20, 38, 37, "CSF-linked soluble tau", "fitted to Study 103 pTau217;\nnot in the clinical score")
  node(20, 38, 25, "Brain soluble tau", "produced from P and C")
  node(43, 60, 25, "Tissue tau T", expression(paste("half-life ", t[1/2], ", seeding share ", phi)))
  link(15, 32.6, 20, 36, col=fig_ink)
  text(16.7, 35.6, "E(t)", cex=0.66, col=fig_ink, adj=c(0.5, 0))
  link(15, 29.4, 20, 26, col=fig_orange, lwd=2.2)
  text(16.9, 25.1, expression(u %*% E(t)), cex=0.66, col=fig_ink, adj=c(0.5, 1))
  link(38, 25, 43, 25)
  link(60, 25, 69, 25)
  text(66.6, 26.4, expression(w[T]), cex=0.85, col=fig_ink)
  # Inflammation lane
  node(1, 15, 9, "Sitagliptin", "DPP-4 inhibition", fill=drug_fill)
  node(20, 38, 9, "Peripheral GLP-1", "quasi-steady state")
  node(43, 60, 9, "Microglia, cytokines C", "activated by plaque;\nadd to tau production")
  link(15, 9, 20, 9)
  link(38, 9, 43, 9, col=fig_orange, lwd=2.2)
  text(40.5, 10.3, "c", cex=0.72, font=3, col=fig_ink, adj=c(0.5, 0))
  link(60, 9, 69, 9)
  text(66.6, 10.4, expression(w[C]), cex=0.85, col=fig_ink)
  # Clinical mapping box
  rect(69, 3.5, 99.5, 54.5, col="#fff6f0", border=fig_ink, lwd=1.3)
  text(84.25, 50.5, "CDR-SB change", cex=0.84, font=2, col=fig_ink)
  text(84.25, 44.5, expression(Delta * "CDR-SB" * (t) == b * t + s * B(t)), cex=0.78, col=fig_ink)
  text(84.25, 37.5, expression(B(t) == w[P] * integral(P/100) + w[T] * integral(T) + w[C] * integral(C)),
       cex=0.74, col=fig_ink)
  text(84.25, 27.5, paste("b and s fitted to the week-76", "placebo and donanemab means",
                          "of TRAILBLAZER-ALZ 2", sep="\n"), cex=0.66, col=fig_muted)
  text(84.25, 14.5, paste("Weights sum to 1 and are set", "by scenario: reference, plaque",
                          "emphasis, tau emphasis,", "amyloid only", sep="\n"), cex=0.66, col=fig_muted)
  # Key
  segments(1, 1.6, 5, 1.6, col=fig_orange, lwd=2.2)
  text(5.8, 1.6, "Assumed transfer coefficient (u or c = 0, 0.5 or 1)", adj=c(0, 0.5),
       cex=0.62, col=fig_muted)
}

# ------------------------------------------------------------------ Figure 3
plot_tau_transfer <- function(directory, traj, coeffs) {
  png(file.path(directory, "figure3_tau_transfer.png"), width=2100, height=1560, res=210)
  on.exit(dev.off())
  layout(matrix(1:4, nrow=2, byrow=TRUE))
  par(mar=c(3.9, 4.4, 2.6, 1.2), mgp=c(2.4, 0.7, 0), las=1, cex=0.92, family="sans")
  alone <- traj[traj$arm == "Donanemab", ]
  combo <- lapply(c(0, 0.5, 1), function(u) traj[traj$arm != "Donanemab" & traj$tau_transfer %in% u, ])
  frame <- function(ylim, ylab, title) {
    plot(NA, xlim=c(0, 78), ylim=ylim, xlab="Week", ylab=ylab, bty="l", xaxt="n")
    title(main=title, font.main=2, cex.main=0.98, adj=0)
    axis(1, at=seq(0, 76, 12))
    abline(h=pretty(ylim), col=fig_grid, lwd=0.8)
    abline(v=52, col=fig_muted, lty=3, lwd=0.9)
  }
  pool <- function(column, title, ylim) {
    frame(ylim, "% of baseline", title)
    lines(alone$week, 100*alone[[column]], col=fig_muted, lwd=2, lty=2)
    for (k in 1:3) lines(combo[[k]]$week, 100*combo[[k]][[column]], col=fig_ramp[k], lwd=2)
  }
  pool("fluid_tau", "A   CSF-linked soluble tau", c(0, 110))
  text(36, 74, "The three etalanetug lines overlap:\nthe fluid response does not\ndepend on brain transfer", cex=0.66, col=fig_muted, adj=0)
  legend("topright", c("Donanemab alone", "With etalanetug, u = 0", "u = 0.5", "u = 1"),
         col=c(fig_muted, fig_ramp), lty=c(2, 1, 1, 1), lwd=2, bty="n", cex=0.7, bg="white")
  pool("brain_soluble_tau", "B   Brain soluble tau", c(0, 110))
  pool("tissue_tau", "C   Tissue tau", c(60, 105))
  text(52.8, 61.5, "donanemab stops", cex=0.62, col=fig_muted, adj=c(0, 0))
  # Panel D: cumulative CDR-SB increment under the reference mapping.
  ref <- coeffs[coeffs$mapping == "Primary", ]
  w <- c(ref$plaque, ref$tissue_tau, ref$inflammation)
  burden <- function(d) as.numeric(as.matrix(d[, c("plaque_years", "tau_years", "cytokine_years")]) %*% w)
  par(mar=c(3.9, 5.4, 2.6, 5.2))
  frame(c(0, 0.025), "", "D   Etalanetug increment, reference mapping")
  title(ylab="CDR-SB points", line=3.9)
  for (k in 1:3) {
    inc <- ref$scale * (burden(alone) - burden(combo[[k]]))
    lines(combo[[k]]$week, inc, col=fig_ramp[k], lwd=2)
    text(76.5, tail(inc, 1), sprintf("u = %s: %.3f", c("0", "0.5", "1")[k], abs(round(tail(inc, 1), 3))),
         pos=4, cex=0.66, col=fig_ink, xpd=NA)
  }
}

# ------------------------------------------------------- Additional file 1
plot_fluid_fit <- function(directory, s103, fit, held_out) {
  png(file.path(directory, "figureS2_fluid_tau_fit.png"), width=2100, height=1150, res=210)
  on.exit(dev.off())
  par(mar=c(4.2, 4.6, 1.4, 1.2), mgp=c(2.6, 0.7, 0), las=1, family="sans")
  reduction <- 100 * (1 - s103$fluid_tau)
  plot(NA, xlim=c(0, 110), ylim=c(0, 75), xlab="Week", ylab="Reduction from baseline (%)",
       bty="l", xaxt="n")
  axis(1, at=seq(0, 108, 12))
  abline(h=seq(0, 70, 10), col=fig_grid, lwd=0.8)
  blocks <- data.frame(start=c(0, 12, 24, 36), end=c(12, 24, 36, 108),
                       dose=c("750 mg", "1,500 mg", "3,000 mg", "4,500 mg"))
  fills <- c("#eef4fc", "#dbe9fb", "#c6dcf8", "#b1cff5")
  for (i in 1:4) {
    rect(blocks$start[i], 69, blocks$end[i], 75, col=fills[i], border=NA)
    text(mean(c(blocks$start[i], blocks$end[i])), 72, blocks$dose[i], cex=0.66, col=fig_ink)
  }
  lines(s103$week, reduction, col=fig_blue, lwd=2)
  points(fit$week, 100*fit$observed, pch=18, cex=1.5, col=fig_ink)
  text(fit$week, 100*fit$observed, sprintf("observed %.1f%%\nn = %d", 100*fit$observed, fit$n),
       pos=c(2, 1), cex=0.66, col=fig_ink, offset=0.9)
  held_out <- held_out[held_out$late_dose_mg == 4500, ]
  points(held_out$week, 100*held_out$observed, pch=5, cex=1.3, lwd=1.6, col=fig_ink)
  text(held_out$week + 1, 100*held_out$observed - 3.5,
       sprintf("observed %.1f%%, n = %d\nnot used in fitting", 100*held_out$observed, held_out$n),
       adj=c(1, 1), cex=0.66, col=fig_ink)
  legend("topleft", inset=c(0.01, 0.1), c("Model, CSF-linked pool", "Study 103 mean, fitted",
         "Study 103 mean, held out"), col=c(fig_blue, fig_ink, fig_ink), lty=c(1, NA, NA),
         pch=c(NA, 18, 5), lwd=c(2, 1, 1.6), bty="n", cex=0.72)
}

plot_pet_stopping <- function(directory, subjects, checks) {
  png(file.path(directory, "figureS1_pet_stopping.png"), width=2100, height=960, res=210)
  on.exit(dev.off())
  layout(matrix(1:2, nrow=1), widths=c(1.15, 1))
  par(mar=c(4.2, 4.4, 2.6, 1.2), mgp=c(2.6, 0.7, 0), las=1, cex=0.92, family="sans")
  ref <- subjects[subjects$pd_cv == 0.35, ]
  breaks <- seq(0, ceiling(max(ref$plaque24)/5)*5, by=5)
  h <- hist(ref$plaque24, breaks=breaks, plot=FALSE)
  plot(NA, xlim=range(breaks), ylim=c(0, max(h$counts)*1.12), xlab="Simulated PET at week 24 (CL)",
       ylab="Subjects", bty="l")
  title(main="A   Week-24 amyloid PET, 35% variability", font.main=2, cex.main=0.95, adj=0)
  rect(h$breaks[-length(h$breaks)] + 0.4, 0, h$breaks[-1] - 0.4, h$counts, col=fig_blue, border=NA)
  abline(v=c(11, 25), col=fig_ink, lty=2, lwd=1)
  text(c(11, 25), max(h$counts)*1.08, c("11 CL", "25 CL"), pos=c(2, 4), cex=0.7, col=fig_ink)
  plot(NA, xlim=c(0.5, 2.5), ylim=c(0, 80), xlab="", ylab="Eligible to stop (%)", xaxt="n", bty="l")
  title(main="B   Cumulative stopping eligibility", font.main=2, cex.main=0.95, adj=0)
  axis(1, at=1:2, labels=c("By week 24", "By week 52"))
  abline(h=seq(0, 80, 20), col=fig_grid, lwd=0.8)
  offs <- c(-0.24, -0.08, 0.08)
  for (k in 1:3) {
    r <- checks[k, ]
    points(1:2 + offs[k], 100*c(r$by24, r$by52), pch=16, cex=1.3, col=fig_ramp[k])
  }
  points(1:2 + 0.24, 100*c(checks$observed_by24[1], checks$observed_by52[1]), pch=18, cex=1.6, col=fig_ink)
  legend("topleft", c("Simulated, CV 0%", "CV 35%", "CV 60%", "TRAILBLAZER-ALZ 2"),
         col=c(fig_ramp, fig_ink), pch=c(16, 16, 16, 18), bty="n", cex=0.7)
}

plot_paired_increments <- function(directory, paired) {
  png(file.path(directory, "figureS3_paired_increments.png"), width=2100, height=900, res=210)
  on.exit(dev.off())
  layout(matrix(1:2, nrow=1))
  par(mar=c(4.2, 4.4, 2.6, 1.2), mgp=c(2.6, 0.7, 0), las=1, cex=0.92, family="sans")
  panel <- function(x, title, col, step) {
    breaks <- seq(floor(min(x)/step)*step, ceiling(max(x)/step)*step, by=step)
    h <- hist(x, breaks=breaks, plot=FALSE)
    q <- quantile(x, c(0.05, 0.5, 0.95))
    plot(NA, xlim=range(breaks), ylim=c(0, max(h$counts)*1.18), xlab="Week-76 increment (CDR-SB points)",
         ylab="Subjects", bty="l")
    title(main=title, font.main=2, cex.main=0.95, adj=0)
    gap <- step*0.08
    rect(h$breaks[-length(h$breaks)] + gap, 0, h$breaks[-1] - gap, h$counts, col=col, border=NA)
    abline(v=q, col=fig_ink, lty=c(3, 1, 3), lwd=c(1, 1.4, 1))
    text(q[2], max(h$counts)*1.12, sprintf("median %.3f", q[2]), pos=4, cex=0.7, col=fig_ink)
  }
  panel(paired$gain_e2814, "A   Etalanetug added to donanemab", fig_blue, 0.001)
  panel(paired$gain_sitagliptin, "B   Sitagliptin added to both antibodies", fig_orange, 0.0005)
}
