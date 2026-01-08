#######################
# Script to plot diversity of an amplicon from MalariaGen vcf
#
# monica.golumbeanu@unibas.ch
# 23.08.2023
# adapted by michaela.zwyer@swisstph.ch
# 30.09.2025
#######################

library(tidyr)
library(plotly)
library(readxl)
library(reshape2)

# calculate the allele frequency

calculate_allele_frequency = function(df_alleles){
  data= read.table(df_alleles, header = FALSE)
  colnames(data) = c("Chromosome", "Position", "Reference", "Alternative", "AC", "AN")
  expanded_data = separate_rows(data, c(Alternative, AC), sep = ",")
  expanded_data$AC = as.double(expanded_data$AC)
  expanded_data$Frequency = expanded_data$AC/expanded_data$AN
  
  return(expanded_data)
}
# Expected heterozygosity

calculate_expected_He = function(marker_tab, window_len = 40) {
  # Total number of samples
  N = 33325 # this is the number for pf8
  N_f = N/(N-1)
  
  start_window = marker_tab$Position[1]
  end_window = marker_tab$Position[nrow(marker_tab)] - window_len
  He_tab = cbind.data.frame(start_pos = start_window:end_window)
  
  for (idx in 1:nrow(He_tab)) {
    # Calculate the He for a window starting from each position
    sel_pos = He_tab$start_pos[idx]
    allele_tab = marker_tab[which(marker_tab$Position >= sel_pos & marker_tab$Position < (sel_pos + window_len)), ]
    n_loci = length(unique(allele_tab$Position))
    He_freq = 0
    for (loc_idx in unique(allele_tab$Position)) {
      allele_tab_loc = allele_tab[which(allele_tab$Position == loc_idx), ]
      p_ref_allele = 1 - sum(allele_tab_loc$Frequency)
      He_freq =  He_freq + (1 - sum(allele_tab_loc$Frequency^2) - p_ref_allele^2)
    }
    # Calculate He
    He_tab[idx, "He"] = N_f*He_freq*(1/n_loci)
  }
  
  return(He_tab)
}

add_mutation_frequencies = function(marker_name, freq_file, marker_start_pos, fig, legend, color, project){
  if(grepl(marker_name, freq_file)) {
    table = read.table(freq_file, header = TRUE)
    table$pos = c(1:nrow(table))
    melted = melt(table, id = "pos")

    # those with a frequency below 0.05 put them as 0
    melted$value = ifelse(melted$value <= 0.05, 0, melted$value)
    # calculate the frequency on a experiment level for each position (sum frequencies divided by number of samples)
    positions =c()
    sum_freq = c()
    for (pos in unique(melted$pos)){
      positions = c(positions, pos)
      sum = sum(melted[melted$pos == pos,]$value)/length(unique(melted[melted$pos == pos,]$variable))
                                                                   
      sum_freq= c(sum_freq, sum)
    }
    
    df = data.frame("pos" = positions, "frequencies" = sum_freq)
  
    # some amplicons consist of multiple parts
    
    if(marker_name == "ama1" & project != "Daniela") {
      if(grepl("D2", freq_file)) {
        df$pos = df$pos + marker_start_pos[which(marker_start_pos$Panel == "Pfama1-D2"), "Start"] - 1
        
      } else {
        df$pos = df$pos + marker_start_pos[which(marker_start_pos$Panel == "Pfama1-D3"), "Start"] - 1
        
      }}
    else if(marker_name %in% c("ama1", "cpp") & project == "Daniela") {
        ampli = paste(strsplit(strsplit(freq_file, "/")[[1]][10], "_")[[1]][4:length(strsplit(strsplit(freq_file, "/")[[1]][10], "_")[[1]])], collapse = "_")
        ampli = substr(ampli, 1, nchar(ampli) - 4)
        df$pos = df$pos + marker_start_pos[which(marker_start_pos$Panel == ampli), "Start"] - 1}
      
    else if(marker_name %in% c("csp", "TRAP", "msp7") & project == "Daniela") {
        ampli = paste(strsplit(strsplit(freq_file, "/")[[1]][10], "_")[[1]][4:length(strsplit(strsplit(freq_file, "/")[[1]][10], "_")[[1]])], collapse = "_")
        ampli = substr(ampli, 1, nchar(ampli) - 4)
        df$pos = marker_start_pos[which(marker_start_pos$Panel == ampli), "End"]- df$pos - 1
        }
      
     # some amplicons are on the reverse strand (trap, csp, msp7, sera2)
    else if (marker_name %in% c("csp", "msp7", "TRAP", "SERA2")) {df$pos = marker_start_pos$End - df$pos - 1} else {
      df$pos = df$pos + marker_start_pos$Start - 1
    }
    for (attribute in names(fig$x$attrs)){if (legend == fig$x$attrs[[attribute]]$name){showlegend = FALSE
    } else {showlegend = TRUE}}
    fig = fig %>% add_trace(data = df, x = ~pos, y = ~frequencies, type = 'scatter',
                            mode = 'markers', name = legend,
                            marker = list(color=color), showlegend = showlegend) 
    
    
  return(fig)} else {
  return(fig)}
}

generate_mutation_fig = function(vcf_extracted_file, tab_metadata, amp_coord, results_file, project) {
  # Retrieve marker name
  #chromosome_name = sub("output_(.*).pf7.txt", "\\1", basename(vcf_extracted_file))
  chromosome_name = sub("allele_frequencies_(.*).txt", "\\1", basename(vcf_extracted_file))
  #search = sub("output_(.*v3)_(.*).pf7.txt", "\\2:\\1", basename(vcf_extracted_file))
  #if (length(strsplit(chromosome_name, "_")[[1]]) > 3){chromosome_name = search}
  marker_info = tab_metadata[grep(chromosome_name, tab_metadata)]
  marker_name = sub(":.*", "", marker_info)
  
  
  # Select marker
  amp_coord = amp_coord[which(amp_coord$Gene_name == marker_name), ]
  marker_classical = as.data.frame(amp_coord[which(amp_coord$Gene_name == marker_name &
                                  amp_coord$Reference == "Classical amplicons"), ])
  marker_new = as.data.frame(amp_coord[which(amp_coord$Gene_name == marker_name &
                                               amp_coord$Paper == "This experiment"), ])
  # calculate the allele frequencies
  
  expanded_data_SNPs = calculate_allele_frequency(vcf_extracted_file)
  # limit this to the range of the amplicons
  
  expanded_data_SNPs = expanded_data_SNPs[(expanded_data_SNPs$Position >= (min(amp_coord$Start)-300)) & (expanded_data_SNPs$Position <= (max(amp_coord$End)+300)), ]
  # Calculate expected heterozygosity
  He = calculate_expected_He(expanded_data_SNPs)
  
  # Select only relevant amplicon positions from the other studies
  amp_coord = amp_coord[which(amp_coord$Start >= min(expanded_data_SNPs$Position) &
                                amp_coord$Start <= max(expanded_data_SNPs$Position)),]
  amp_coord$increment = seq(1.05, 1.05+(nrow(amp_coord)-1)*0.03, 0.03)
  
  # Calculate coordinates of candidate regions for primers
  colnames(He) = c("Position", "He")
  merged_tab = merge(He, expanded_data_SNPs[, c("Position", "Frequency")], by = "Position", all = T)
  merged_tab[which(is.na(merged_tab$Frequency)), "Frequency"] = 0
  merged_tab = merged_tab %>% group_by(Position) %>% summarise(He = mean(He), Frequency = max(Frequency))
  
  candidate_for_priors = merged_tab[which(merged_tab$He <= mean(merged_tab$He, na.rm = TRUE) &
                                            merged_tab$Frequency <=0.001), "Position"]
  
  start_indices = which(diff(candidate_for_priors$Position) != 1) + 1
  end_indices = c(start_indices[-1] - 1, length(candidate_for_priors$Position))
  candidates_primers = cbind.data.frame(candidate_for_priors$Position[start_indices],
                                        candidate_for_priors$Position[end_indices])
  colnames(candidates_primers) = c("Start", "End")
  
  # interactive plot
  fig = plot_ly(data = expanded_data_SNPs , x = ~Position, y = ~Frequency,
                type = 'scatter', mode = 'markers', name = "Mutation frequencies MalariaGen") %>%
    layout(xaxis = list(tickformat = "digits", hoverformat = '.0f'), yaxis = list(tickformat = "digits", hoverformat = '.2f'), title = marker_info)
  
  for (i in 1:nrow(candidates_primers)) {
    fig = fig %>% add_trace(
      type = "scatter",
      mode = "lines",
      name = "Conserved\nregions",
      fill = "toself",
      x = c(candidates_primers$Start[i], candidates_primers$End[i], candidates_primers$End[i], candidates_primers$Start[i]),
      y = c(0, 0, 1, 1),
      fillcolor = "rgba(255, 0, 0, 0.2)",
      showlegend = FALSE,
      line = list(color = "rgba(255, 0, 0, 0.2)")) %>%
      layout(
        yaxis = list(
          tickmode = "array",
          tickvals = seq(0, 1, 0.05)
        )
      )
    
  }
  
  # Add data from Sara
  files = list.files("../GROUP/analysis_AmpSeq_Sara/output_files2/", pattern = "mismatchRate_rate", full.names = TRUE)
  for (file in files) {marker_start_pos = marker_classical
    fig = add_mutation_frequencies(marker_name, file, marker_start_pos, fig, "Mutation frequencies Cantoreggi et al., 2025",  "#68228B", "Sara")
  }
  
  # Add data from Annina
  files = list.files("../GROUP/analysis_AmpSeq_Annina/output_files/", pattern = "mismatchRate_rate_", full.names = TRUE)
  for (file in files) {marker_start_pos = marker_classical
    fig = add_mutation_frequencies(marker_name, file, marker_start_pos, fig, "Mutation frequencies Schnoz et al., 2024",  "#2E8B57", "Annina")
  }
  # Add data from this study
  files = list.files("../GROUP/Daniela_KAFLUM_Paragon/Analysis/Results/", pattern = "mismatchRate_rate", full.names = TRUE)
  for (file in files) {marker_start_pos = marker_new
  fig = add_mutation_frequencies(marker_name, file, marker_start_pos, fig, "Mutation frequencies this study",  "#8B8682", "Daniela" )
  }
  
  colors <- c("4CAST and AMPLseq LaVerriere et al., 2022" = "#00EE76", "AMPLseq LaVerriere et al., 2022"  = "#00EE76", "Paragon HeOME v1 Tessema et al., 2020" = "#8B4513", "PGD858.4" = "#008B8B", "PGD858.1" = "#008B8B", "SpotMalaria.v2 Jacob et al., 2021" = "#9932CC", "Holzschuh et al., 2023" = "#1E90FF", "Pf AmpliSeq Kattenberg et al., 2023" = "#FF7F00", "Mad4Hatter Aranda-Diaz et al., 2025" = "#FF1493", "Classical amplicons" =  "#27408B")
  amp_coord$color <- colors[amp_coord$Reference]
  fig = fig %>%
    add_trace(data = He, x = ~Position, y = ~He, type = 'scatter',
              mode = 'lines', name = "calculated He",
              line = list(color="red", width=2)) %>%
    add_segments(
      data = amp_coord, x = ~Start, xend = ~End,
      y = amp_coord$increment, yend = amp_coord$increment, color = I(amp_coord$color),
      hoverinfo = "text", name = ~Reference, cliponaxis = FALSE)
  
  

  
  # save figure to file
  htmlwidgets::saveWidget(
    widget = fig,
    file = paste0(results_file, "figure_", marker_name, "_mut_profile_malariaGEN.html"),
    selfcontained = TRUE)
  
  # Classical ggplot
  # ggplot(expanded_data_SNPs, aes(x = Position, y = Frequency, color = Alternative)) + geom_point()
  
  # Write to file the SNP coordinates
  data_file = paste0(results_file, marker_name, "_SNPs_malariaGEN.csv")
  write.csv(expanded_data_SNPs, data_file, row.names = FALSE)
  
  # Write the coordinates of the conserved regions to file
  
  
  return(fig)
}

#args <- commandArgs(trailingOnly = TRUE)

#tab_metadata = c("cpmp:Pf3D7_01_v3:178087-180790", "csp:Pf3D7_03_v3:221352-221638","ama1:Pf3D7_11_v3:1293856-1295724", "msp7:Pf3D7_13_v3:1419237-1420141", "cpp:Pf3D7_14_v3:3120480-3121849", "TRAP:Pf3D7_13_v3:1464895-1419566","SERA2:Pf3D7_02_v3:317422-321552")


tab_metadata = c("cpmp:Pf3D7_01_v3:177187-181825", "csp:Pf3D7_03_v3:221112-223145", "ama1:Pf3D7_11_v3:1292966-1296696", "msp7:Pf3D7_13_v3:1418213-1421552", "cpp:Pf3D7_14_v3:3120480-3121849", "TRAP:Pf3D7_13_v3:1464895-1466619", "SERA2:Pf3D7_02_v3:317422-321552")


extracted_vcf_files = list.files(path = "../GROUP/DATA/malariagen_pf8/VCF/", pattern = "allele_frequencies_", full.names = TRUE)

#extracted_vcf_files = list.files(path = "../GROUP/analysis_AmpSeq_Daniela_Monica/panel_design_analysis/mutations_malariaGEN/", pattern = "output_", full.names = TRUE)

amplicons_other_studies = read_xlsx("~/Malaria/Daniela/data/interim/Microamplicons per panel_updated.xlsx", sheet = 1)
colnames(amplicons_other_studies) = c("Chromosome", "Gene_code", "Gene_name", "Start", "End", "Panel", "Reference", "Paper", "Comment", "Comment2")
amplicons_other_studies$Start = as.double(amplicons_other_studies$Start)
amplicons_other_studies$End = as.double(amplicons_other_studies$End)

figure_file = "../GROUP/analysis_AmpSeq_Daniela_Monica/Review_panels_figures/"

for (vcf in extracted_vcf_files) {
  fig_mutations = generate_mutation_fig(vcf, tab_metadata, amplicons_other_studies, figure_file)
}
