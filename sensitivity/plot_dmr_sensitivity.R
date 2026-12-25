# Compare the unexpanded and expanded estimates on the exact same samples.
# Usage: Rscript plot_dmr_sensitivity.R sensitivity_details.tsv comparison.png
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
data <- read.delim(args[1], check.names = FALSE)
labels <- c(delivery = "Mode of delivery", weight_gain = "Gestational weight gain",
            body_fat = "Body fat percentage", bmi = "Same-visit BMI")
group_labels <- c(Overall = "Overall", Boys = "Boys", Girls = "Girls")
data$covariate <- factor(data$term,levels=names(labels),labels=labels)
data$stratum <- factor(data$group, levels=names(group_labels), labels=group_labels)
stopifnot(all(table(data$covariate) == 38L), !anyNA(data$stratum))
bound <- 5*ceiling(max(abs(c(data$base_beta_pp,data$adjusted_beta_pp)))/5)
breaks <- pretty(c(-bound,bound), n=5)
colours <- c(Overall = "#254D74", Boys = "#137C7A", Girls = "#B76A22")
fig <- ggplot(data,aes(x=base_beta_pp,y=adjusted_beta_pp)) +
    geom_hline(yintercept=0,linewidth=.36,colour="#B9C3CA") +
    geom_vline(xintercept=0,linewidth=.36,colour="#B9C3CA") +
    geom_abline(intercept=0,slope=1,linetype="22",linewidth=.53,colour="#77828C") +
    geom_point(aes(fill=stratum,shape=stratum),size=2.95,stroke=.34,
        alpha=.86,colour="#20303F") +
    scale_fill_manual(values=colours) +
    scale_shape_manual(values=c(Overall=21,Boys=22,Girls=24)) +
    scale_x_continuous(breaks=breaks) +
    scale_y_continuous(breaks=breaks) +
    coord_fixed(ratio=1,xlim=c(-bound,bound),ylim=c(-bound,bound)) +
    facet_wrap(vars(covariate),ncol=2) +
    labs(x="Baseline GDM effect (percentage points)",
        y="Adjusted GDM effect (percentage points)",fill=NULL,shape=NULL) +
    theme_bw(base_size=12.5) +
    theme(
        panel.grid.minor=element_blank(),
        panel.grid.major=element_line(color="#E7ECF0",linewidth=.28),
        panel.border=element_rect(colour="#A3B0BA",linewidth=.45),
        panel.spacing=grid::unit(13,"pt"),
        strip.background=element_rect(fill="#EEF3F7",colour="#A3B0BA",linewidth=.45),
        strip.text=element_text(face="bold",colour="#233B50",margin=margin(5,0,5,0)),
        axis.title=element_text(colour="#20303F"),
        axis.text=element_text(colour="#415365"),
        legend.position="bottom",legend.margin=margin(3,0,2,0),
        plot.margin=margin(12,18,10,13)
    )
ggsave(args[2],fig,width=9.2,height=8.6,dpi=300,device="png",bg="white")

