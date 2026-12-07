#============================================================
#02_RNAseq_DESeq2_Analysis.R
#mapping-rate plots and the main monocyte/MDM DESeq2 analyses.
#============================================================

#this script uses shared package and path configuration.
#open the repository's .Rproj file, copy config.example.R to config.R,
#edit local paths in config.R, then run this script.
source("00_Setup.R")

#============================================================================
#FastQC quality-control plots for the 24 paired-end study samples
#
#required inputs are the four MultiQC-exported FastQC TSV files in
#fastqc_dir. The sample columns are expected to cover sample IDs
#22160XR-04-01 through 22160XR-04-24, with forward and reverse reads.
#the per-sequence quality score plot retains the original manual editing
#step; see the comments in that subsection and README.md.
#============================================================================

fastqc_required_files <- c(
  "fastqc_per_base_sequence_quality_plot.tsv",
  "fastqc_per_sequence_gc_content_plot.tsv",
  "fastqc_per_sequence_quality_scores_plot.tsv",
  "fastqc_sequence_counts_plot.tsv"
)
fastqc_missing_files <- fastqc_required_files[
  !file.exists(file.path(fastqc_mono_dir, fastqc_required_files))
]
if (length(fastqc_missing_files) > 0) {
  stop(
    "The following FastQC TSV files were not found in fastqc_mono_dir: ",
    paste(fastqc_missing_files, collapse = ", ")
  )
}
fastqc_missing_files <- fastqc_required_files[
  !file.exists(file.path(fastqc_mdm_dir, fastqc_required_files))
]
if (length(fastqc_missing_files) > 0) {
  stop(
    "The following FastQC TSV files were not found in fastqc_mdm_dir: ",
    paste(fastqc_missing_files, collapse = ", ")
  )
}

######################### FASTQC - MONOCYTES ################################
per_base_seq_qual <- read_tsv(file.path(fastqc_mono_dir, "fastqc_per_base_sequence_quality_plot.tsv"), show_col_types = FALSE)
gc_cont <- read_tsv(file.path(fastqc_mono_dir, "fastqc_per_sequence_gc_content_plot.tsv"), show_col_types = FALSE)
seq_count <- read_tsv(file.path(fastqc_mono_dir, "fastqc_sequence_counts_plot.tsv"), show_col_types = FALSE)

#plotting per base sequence quality scores
#edit table so headings in first column are column headings with data in rows below
per_base_seq_qual_without_headings <- per_base_seq_qual[,-1] #remove table headings
transposed_per_base_seq_qual <- t(per_base_seq_qual_without_headings) #rotate table and data 90 degrees
transposed_per_base_seq_qual <- as.data.frame(transposed_per_base_seq_qual) #convert to a data frame
colnames(transposed_per_base_seq_qual) <- per_base_seq_qual$Sample #insert the original table headings as column headings
transposed_per_base_seq_qual$`Position (bp)` <- 1:nrow(transposed_per_base_seq_qual) #insert a column for the base positions

#set-up blank plot with x and y labels
plot(x = c(0, 40), y = c(34, 40), type = "n", xlab = "Position (bp)", ylab = "Phred Score")

#define sample names and forward/reverse reads
samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
read_types <- c("forward", "reverse")

#add line graphs on single set of axes for each forward and reverse read using for loop
for (sample in samples) 
  {
    for (read_type in read_types) 
      {
          color <- ifelse(read_type == "forward", "blue", "red")
          column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
         lines(transposed_per_base_seq_qual$`Position (bp)`, transposed_per_base_seq_qual[[column_name]], type = "l", col = color)
      }
  }

#add legend
legend("bottomleft", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)

#plotting gc content
#edit table so headings in first column are column headings with data in rows below
gc_cont_without_headings <- gc_cont[,-1] #remove table headings
transposed_gc_cont <- t(gc_cont_without_headings) #rotate table and data 90 degrees
transposed_gc_cont <- as.data.frame(transposed_gc_cont) #convert to a data frame
colnames(transposed_gc_cont) <- gc_cont$Sample #insert the original table headings as column headings
transposed_gc_cont$`% GC` <- 1:nrow(transposed_gc_cont) #insert a column for the % GC

#set-up blank plot with x and y labels
plot(x = c(0, 100), y = c(0, 4), type = "n", xlab = "% GC", ylab = "Sequences (%)")

#define sample names and forward/reverse reads
samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
read_types <- c("forward", "reverse")

#add line graphs on single set of axes for each forward and reverse read using for loop
for (sample in samples) 
  {
     for (read_type in read_types) 
       {
           color <- ifelse(read_type == "forward", "blue", "red")
           column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
           lines(transposed_gc_cont$`% GC`, transposed_gc_cont[[column_name]], type = "l", col = color)
       }
  }

#add legend
legend("topright", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)

#plotting per sequence quality scores
#edit the data frame so that there is one column for the x-values (Phred scale: 0 to 40) and subsequent columns with the y-values for each sample (the read counts)
#per_seq_qual_data <- read.delim(file.path(fastqc_mono_dir, "fastqc_per_sequence_quality_scores_plot.tsv"), header = FALSE, stringsAsFactors = FALSE) #input .tsv file with tab delimiters
#transposed_per_seq_qual <- t(per_seq_qual_data) #rotate table and data 90 degrees
#transposed_per_seq_qual <- as.data.frame(transposed_per_seq_qual) #convert to a data frame
#write.csv(transposed_per_seq_qual, file.path(output_dir, "transposed_per_sequence_quality.csv"), row.names = FALSE) #save the data frame as .csv to manually edit in Excel
#manually edited the data frame in Excel, renamed it to edited_transposed_per_sequence_quality AND SAVED IT AS A .TXT (TAB DELIMITED FILE)
edited_per_seq_qual_file <- file.path(fastqc_mono_dir, "edited_transposed_per_sequence_quality.txt")
if (file.exists(edited_per_seq_qual_file)) {
  per_seq_qual <- read_delim(edited_per_seq_qual_file, delim = "\t", show_col_types = FALSE) #read in the manually edited data file
per_seq_qual <- as.data.frame(per_seq_qual)

#set-up blank plot with x and y labels
plot(x = c(0, 40), y = c(0, 20000000), type = "n", xlab = "Mean Sequence Quality (Phred Score)", ylab = "Count") # <- change y-axis limit as required

#define sample names and forward/reverse reads
samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
read_types <- c("forward", "reverse")

#add line graphs on single set of axes for each forward and reverse read using for loop
for (sample in samples) 
  {
      for (read_type in read_types)
        {
           color <- ifelse(read_type == "forward", "blue", "red")
           column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
           lines(per_seq_qual$Phred, per_seq_qual[[column_name]], type = "l", col = color)
        }
}

#add legend
legend("topleft", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)
} else {
  message("Per-sequence quality score plot skipped: create edited_transposed_per_sequence_quality.txt using the exported results/transposed_per_sequence_quality.csv, then save it in the configured FastQC input folder.")
}

######################### FASTQC - MDMS ################################
per_base_seq_qual <- read_tsv(file.path(fastqc_mdm_dir, "fastqc_per_base_sequence_quality_plot.tsv"), show_col_types = FALSE)
gc_cont <- read_tsv(file.path(fastqc_mdm_dir, "fastqc_per_sequence_gc_content_plot.tsv"), show_col_types = FALSE)
seq_count <- read_tsv(file.path(fastqc_mdm_dir, "fastqc_sequence_counts_plot.tsv"), show_col_types = FALSE)

#plotting per base sequence quality scores
#edit table so headings in first column are column headings with data in rows below
per_base_seq_qual_without_headings <- per_base_seq_qual[,-1] #remove table headings
transposed_per_base_seq_qual <- t(per_base_seq_qual_without_headings) #rotate table and data 90 degrees
transposed_per_base_seq_qual <- as.data.frame(transposed_per_base_seq_qual) #convert to a data frame
colnames(transposed_per_base_seq_qual) <- per_base_seq_qual$Sample #insert the original table headings as column headings
transposed_per_base_seq_qual$`Position (bp)` <- 1:nrow(transposed_per_base_seq_qual) #insert a column for the base positions

#set-up blank plot with x and y labels
plot(x = c(0, 40), y = c(34, 40), type = "n", xlab = "Position (bp)", ylab = "Phred Score")

#define sample names and forward/reverse reads
samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
read_types <- c("forward", "reverse")

#add line graphs on single set of axes for each forward and reverse read using for loop
for (sample in samples) 
{
  for (read_type in read_types) 
  {
    color <- ifelse(read_type == "forward", "blue", "red")
    column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
    lines(transposed_per_base_seq_qual$`Position (bp)`, transposed_per_base_seq_qual[[column_name]], type = "l", col = color)
  }
}

#add legend
legend("bottomleft", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)

#plotting gc content
#edit table so headings in first column are column headings with data in rows below
gc_cont_without_headings <- gc_cont[,-1] #remove table headings
transposed_gc_cont <- t(gc_cont_without_headings) #rotate table and data 90 degrees
transposed_gc_cont <- as.data.frame(transposed_gc_cont) #convert to a data frame
colnames(transposed_gc_cont) <- gc_cont$Sample #insert the original table headings as column headings
transposed_gc_cont$`% GC` <- 1:nrow(transposed_gc_cont) #insert a column for the % GC

#set-up blank plot with x and y labels
plot(x = c(0, 100), y = c(0, 4), type = "n", xlab = "% GC", ylab = "Sequences (%)")

#define sample names and forward/reverse reads
samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
read_types <- c("forward", "reverse")

#add line graphs on single set of axes for each forward and reverse read using for loop
for (sample in samples) 
{
  for (read_type in read_types) 
  {
    color <- ifelse(read_type == "forward", "blue", "red")
    column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
    lines(transposed_gc_cont$`% GC`, transposed_gc_cont[[column_name]], type = "l", col = color)
  }
}

#add legend
legend("topright", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)

#plotting per sequence quality scores
#edit the data frame so that there is one column for the x-values (Phred scale: 0 to 40) and subsequent columns with the y-values for each sample (the read counts)
#per_seq_qual_data <- read.delim(file.path(fastqc_mdm_dir, "fastqc_per_sequence_quality_scores_plot.tsv"), header = FALSE, stringsAsFactors = FALSE) #input .tsv file with tab delimiters
#transposed_per_seq_qual <- t(per_seq_qual_data) #rotate table and data 90 degrees
#transposed_per_seq_qual <- as.data.frame(transposed_per_seq_qual) #convert to a data frame
#write.csv(transposed_per_seq_qual, file.path(output_dir, "transposed_per_sequence_quality.csv"), row.names = FALSE) #save the data frame as .csv to manually edit in Excel
#manually edited the data frame in Excel, renamed it to edited_transposed_per_sequence_quality AND SAVED IT AS A .TXT (TAB DELIMITED FILE)
edited_per_seq_qual_file <- file.path(fastqc_mdm_dir, "edited_transposed_per_sequence_quality.txt")
if (file.exists(edited_per_seq_qual_file)) {
  per_seq_qual <- read_delim(edited_per_seq_qual_file, delim = "\t", show_col_types = FALSE) #read in the manually edited data file
  per_seq_qual <- as.data.frame(per_seq_qual)
  
  #set-up blank plot with x and y labels
  plot(x = c(0, 40), y = c(0, 20000000), type = "n", xlab = "Mean Sequence Quality (Phred Score)", ylab = "Count") # <- change y-axis limit as required
  
  #define sample names and forward/reverse reads
  samples <- paste0("22160XR-04-", sprintf("%02d", 1:24))
  read_types <- c("forward", "reverse")
  
  #add line graphs on single set of axes for each forward and reverse read using for loop
  for (sample in samples) 
  {
    for (read_type in read_types)
    {
      color <- ifelse(read_type == "forward", "blue", "red")
      column_name <- paste0(sample, "_S0_L001_001_fastq_", read_type)
      lines(per_seq_qual$Phred, per_seq_qual[[column_name]], type = "l", col = color)
    }
  }
  
  #add legend
  legend("topleft", legend = c("Forward Reads", "Reverse Reads"), col = c("blue", "red"), lty = 1)
} else {
  message("Per-sequence quality score plot skipped: create edited_transposed_per_sequence_quality.txt using the exported results/transposed_per_sequence_quality.csv, then save it in the configured FastQC input folder.")
}

#####################################

#plotting sequence duplicate counts - as raw counts
#create a data frame for the sequence counts
count_data <- data.frame(seq_count)
count_data_long <- count_data %>% gather(key = "ReadType", value = "Count", Unique.Reads, Duplicate.Reads) #convert the data frame so each read count is assigned to its own sample (label) and grouped by unique/duplicate

#change sample names (monocytes)
count_data_long$Sample <- recode(
  count_data_long$Sample,
  "22160XR-04-01_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-01_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-02_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-02_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-03_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-03_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-04_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-04_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-05_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-05_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-06_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-06_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-07_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-07_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-08_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-08_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-09_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-09_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-10_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-10_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-11_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-11_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-12_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-12_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#change sample names (MDMs)
count_data_long$Sample <- recode(
  count_data_long$Sample,
  "22160XR-04-13_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-13_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-14_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-14_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-15_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-15_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-16_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-16_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-17_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-17_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-18_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-18_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-19_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-19_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-20_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-20_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-21_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-21_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-22_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-22_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-23_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-23_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-24_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-24_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#plot a horizontal stacked bar plot
ggplot(count_data_long, aes(x = Sample, y = Count, fill = ReadType)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("Unique.Reads" = "blue", "Duplicate.Reads" = "red")) + #change the colours of the bars
  coord_flip() +  #swap the coordinates to make it horizontal
  theme_minimal() +
  labs(x = "Sample", y = "Read Count") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), #rotate x-axis labels by 90 degrees so they can be read horizontally
        panel.grid.major = element_blank(),  #remove major gridlines behind plot
        panel.grid.minor = element_blank())  #remove minor gridlines behind plot

#plotting sequence duplicate counts - as percentages
#create a data frame for the sequence counts
count_data <- data.frame(seq_count)
count_data <- count_data %>% mutate(TotalReads = Unique.Reads + Duplicate.Reads) #calculate the total number of reads for each sample
count_data_long <- count_data %>% gather(key = "ReadType", value = "Count", Unique.Reads, Duplicate.Reads) %>% group_by(Sample) %>% mutate(Percentage = Count / TotalReads * 100) %>% ungroup() #convert the data frame so each read count is assigned to its own sample (label) and grouped by unique/duplicate and calculate percentages

#change sample names (monocytes)
count_data_long$Sample <- recode(
  count_data_long$Sample,
  "22160XR-04-01_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-01_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-02_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-02_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-03_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-03_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-07_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-07_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-08_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-08_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-09_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-09_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-04_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-04_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-05_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-05_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-06_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-06_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-10_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-10_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-11_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-11_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-12_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-12_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#change sample names (MDMs)
count_data_long$Sample <- recode(
  count_data_long$Sample,
  "22160XR-04-13_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-13_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-14_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-14_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-15_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-15_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-19_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-19_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-20_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-20_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-21_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-21_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-16_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-16_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-17_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-17_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-18_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-18_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-22_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-22_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-23_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-23_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-24_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-24_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#set the order of the sample names
sample_order <- c(
  "Control Forward Rep 1",
  "Control Reverse Rep 1",
  "Control Forward Rep 2",
  "Control Reverse Rep 2",
  "Control Forward Rep 3",
  "Control Reverse Rep 3",
  "IFN-α Forward Rep 1",
  "IFN-α Reverse Rep 1",
  "IFN-α Forward Rep 2",
  "IFN-α Reverse Rep 2",
  "IFN-α Forward Rep 3",
  "IFN-α Reverse Rep 3",
  "1,25D3 Forward Rep 1",
  "1,25D3 Reverse Rep 1",
  "1,25D3 Forward Rep 2",
  "1,25D3 Reverse Rep 2",
  "1,25D3 Forward Rep 3",
  "1,25D3 Reverse Rep 3",
  "1,25D3+IFN-α Forward Rep 1",
  "1,25D3+IFN-α Reverse Rep 1",
  "1,25D3+IFN-α Forward Rep 2",
  "1,25D3+IFN-α Reverse Rep 2",
  "1,25D3+IFN-α Forward Rep 3",
  "1,25D3+IFN-α Reverse Rep 3")

count_data_long$Sample <- factor(count_data_long$Sample, levels = sample_order)

#plot a horizontal stacked bar plot
ggplot(count_data_long, aes(x = Sample, y = Percentage, fill = ReadType)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("Unique.Reads" = "blue", "Duplicate.Reads" = "red")) + #change the colours of the bars
  coord_flip() +  #swap the coordinates to make it horizontal
  theme_minimal() +
  labs(x = "Sample", y = "Read Percentage (%)") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1), #rotate x-axis labels by 90 degrees so they can be read horizontally
        axis.text.y = element_text(face = "bold"),
        panel.grid.major = element_blank(),  #remove major gridlines behind plot
        panel.grid.minor = element_blank())   #remove minor gridlines behind plot

#plotting total raw read counts
count_data <- count_data %>% mutate(TotalReads = Unique.Reads + Duplicate.Reads) #calculate the total number of reads per sample

#change sample names (monocytes)
count_data$Sample <- recode(
  count_data$Sample,
  "22160XR-04-01_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-01_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-02_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-02_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-03_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-03_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-04_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-04_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-05_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-05_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-06_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-06_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-07_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-07_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-08_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-08_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-09_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-09_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-10_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-10_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-11_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-11_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-12_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-12_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#change sample names (MDMs)
count_data$Sample <- recode(
  count_data$Sample,
  "22160XR-04-13_S0_L001_001_fastq_forward" = "Control Forward Rep 1",
  "22160XR-04-13_S0_L001_001_fastq_reverse" = "Control Reverse Rep 1",
  "22160XR-04-14_S0_L001_001_fastq_forward" = "Control Forward Rep 2",
  "22160XR-04-14_S0_L001_001_fastq_reverse" = "Control Reverse Rep 2",
  "22160XR-04-15_S0_L001_001_fastq_forward" = "Control Forward Rep 3",
  "22160XR-04-15_S0_L001_001_fastq_reverse" = "Control Reverse Rep 3",
  "22160XR-04-16_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 1",
  "22160XR-04-16_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 1",
  "22160XR-04-17_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 2",
  "22160XR-04-17_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 2",
  "22160XR-04-18_S0_L001_001_fastq_forward" = "1,25D3 Forward Rep 3",
  "22160XR-04-18_S0_L001_001_fastq_reverse" = "1,25D3 Reverse Rep 3",
  "22160XR-04-19_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 1",
  "22160XR-04-19_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 1",
  "22160XR-04-20_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 2",
  "22160XR-04-20_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 2",
  "22160XR-04-21_S0_L001_001_fastq_forward" = "IFN-α Forward Rep 3",
  "22160XR-04-21_S0_L001_001_fastq_reverse" = "IFN-α Reverse Rep 3",
  "22160XR-04-22_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 1",
  "22160XR-04-22_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 1",
  "22160XR-04-23_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 2",
  "22160XR-04-23_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 2",
  "22160XR-04-24_S0_L001_001_fastq_forward" = "1,25D3+IFN-α Forward Rep 3",
  "22160XR-04-24_S0_L001_001_fastq_reverse" = "1,25D3+IFN-α Reverse Rep 3")

#set the order of the sample names
sample_order <- c(
  "Control Forward Rep 1",
  "Control Reverse Rep 1",
  "Control Forward Rep 2",
  "Control Reverse Rep 2",
  "Control Forward Rep 3",
  "Control Reverse Rep 3",
  "IFN-α Forward Rep 1",
  "IFN-α Reverse Rep 1",
  "IFN-α Forward Rep 2",
  "IFN-α Reverse Rep 2",
  "IFN-α Forward Rep 3",
  "IFN-α Reverse Rep 3",
  "1,25D3 Forward Rep 1",
  "1,25D3 Reverse Rep 1",
  "1,25D3 Forward Rep 2",
  "1,25D3 Reverse Rep 2",
  "1,25D3 Forward Rep 3",
  "1,25D3 Reverse Rep 3",
  "1,25D3+IFN-α Forward Rep 1",
  "1,25D3+IFN-α Reverse Rep 1",
  "1,25D3+IFN-α Forward Rep 2",
  "1,25D3+IFN-α Reverse Rep 2",
  "1,25D3+IFN-α Forward Rep 3",
  "1,25D3+IFN-α Reverse Rep 3")

count_data$Sample <- factor(count_data$Sample, levels = sample_order)

#plot a horizontal bar plot for total reads with total read values on the ends of the bars
ggplot(count_data, aes(x = Sample, y = TotalReads)) +
  geom_bar(stat = "identity", fill = "black") +
  coord_flip() +  #swap the coordinates to make it horizontal
  theme_minimal() +
  labs(x = element_blank(), y = "Total Read Count") +
  theme(axis.text.x = element_text(angle = 90, hjust = 1),  #rotate x-axis labels by 90 degrees so they can be read horizontally
        axis.text.y = element_text(face = "bold", size = 15),
        panel.grid.major = element_blank(),  #remove major gridlines behind plot
        panel.grid.minor = element_blank()) +   #remove minor gridlines behind plot
  geom_text(aes(x = Sample, y = TotalReads, label = TotalReads), 
            hjust = -0.1, size = 3.5, check_overlap = TRUE)   #add total read count labels at the end of each bar

#######################################################################################
#bar graphs for Salmon mapping rates

#initialise variables
samples <- c("Control R1", "Control R2", "Control R3", "IFN-α R1", "IFN-α R2", "IFN-α R3", "1,25D3 R1", "1,25D3 R2", "1,25D3 R3", "1,25D3+IFN-α R1", "1,25D3+IFN-α R2", "1,25D3+IFN-α R3")
mono_rates <- c(85.3106, 86.6062, 80.9718, 84.8016, 85.8521, 78.8502, 84.065, 85.0247, 80.3814, 84.6379, 86.1142, 82.6035)
mdm_rates <- c(82.977, 88.0717, 82.894, 85.4975, 87.9993, 83.5836, 76.938, 86.098, 79.0873, 83.7994, 78.7658, 78.3605)
mono_colours <- c("#DC3977", "#DC3977", "#DC3977", "#A550BB", "#A550BB", "#A550BB", "#7C1D6F", "#7C1D6F", "#7C1D6F", "#BCA0DC", "#BCA0DC", "#BCA0DC")
mdm_colours <- c("#D6EAF8", "#D6EAF8", "#D6EAF8", "#14183d", "#14183d", "#14183d", "#045275", "#045275", "#045275", "#5AA2F6", "#5AA2F6", "#5AA2F6")

#for monocytes
#create data frame
numbers <- data.frame(samples, mono_rates, mono_colours)

#ensure 'samples' is a factor with levels in the correct order
numbers$samples <- factor(numbers$samples, levels = samples)

#plot
ggplot(numbers, aes(x=samples, y=mono_rates, fill=samples)) +
  geom_bar(position="dodge", stat="identity") + 
  scale_y_continuous(limits = c(0, 100)) +
  scale_fill_manual(values = mono_colours) + 
  labs(x = "Sample", y = "Average Mapping Rate (%)") +
  theme(axis.title.x = element_text(size = 20, face = "bold", color = "black"), axis.title.y = element_text(size = 20, face = "bold", color = "black"), axis.text.x = element_text(size = 20, face = "bold", color = "black"), axis.text.y = element_text(size = 18, face = "bold", color = "black"), axis.line = element_line(color = "lightgrey", size =0.2), panel.background = element_blank(), legend.position = "none") 

#for MDMs
#create data frame
numbers <- data.frame(samples, mdm_rates, mdm_colours)

#ensure 'samples' is a factor with levels in the correct order
numbers$samples <- factor(numbers$samples, levels = samples)

#plot
ggplot(numbers, aes(x=samples, y=mdm_rates, fill=samples)) +
  geom_bar(position="dodge", stat="identity") + 
  scale_y_continuous(limits = c(0, 100)) + 
  scale_fill_manual(values = mdm_colours) +
  labs(x = "Sample", y = "Average Mapping Rate (%)") +
  theme(axis.title.x = element_text(size = 20, face = "bold", color = "black"), axis.title.y = element_text(size = 20, face = "bold", color = "black"), axis.text.x = element_text(size = 20, face = "bold", color = "black"), axis.text.y = element_text(size = 18, face = "bold", color = "black"), axis.line = element_line(color = "lightgrey", size =0.2), panel.background = element_blank(), legend.position = "none")

#########################################################################################################################################
####################MONOCYTE ANALYSIS WITH BLOCKING FACTOR FOR REPLICATE###############################################################
#########################################################################################################################################

####preparation of tximport dataframes ####
#creating a table to pair transcript IDs with corresponding gene IDs
#function to create the tx2gene file
tx2gene_creation = function(gtf_file)
{
  #intaking the .gtf file as binary
  temp1 = txdbmaker::makeTxDbFromGFF(file = gtf_file, format = "gtf")
  #extracting the required information
  temp2 = AnnotationDbi::keys(x = temp1,
                              keytype = 'TXNAME')
  #selecting the required information
  temp = AnnotationDbi::select(temp1,
                               keys = temp2,
                               columns = 'GENEID',
                               keytype = 'TXNAME')
  return(temp)
}

#running the function to create tx2gene file
tx2gene = tx2gene_creation(annotation_gtf)

####importing salmon result files for samples using tximport####
files = c(file.path(study_salmon_mono_dir, "22160XR-04-01_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-02_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-03_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-07_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-08_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-09_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-04_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-05_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-06_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-10_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-11_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-12_S0_L001", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#meta information table for the input to DESeq2
metadata <- data.frame(
  Replicate = factor(c(1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)),
  VD = factor(c("No", "No", "No", "No", "No", "No", "Yes", "Yes", "Yes", "Yes", "Yes", "Yes")),
  IFN = factor(c("No", "No", "No", "Yes", "Yes", "Yes", "No", "No", "No", "Yes", "Yes", "Yes")))

#set the reference levels for each factor
metadata$Replicate <- relevel(metadata$Replicate, ref = "1")
metadata$VD <- relevel(metadata$VD, ref = "No")
metadata$IFN <- relevel(metadata$IFN, ref = "No")

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

############################################################################################################################################################
###################Cook's distance - is determined for each gene in each sample (Is there a sample whose count for any particular gene has an unusually large influence on the fitted negative-binomial model?) #######################################
#importing the gene count matrix into DESeq2 format
#without blocking object
dds_noblock <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                        colData = metadata,
                                        design = ~ IFN*VD)
#with blocking object
dds_block <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                      colData = metadata,
                                      design = ~ Replicate + IFN*VD)

#running the differential expression analysis
#without blocking object
dds_noblock <- DESeq(object = dds_noblock, test = 'Wald')
#with blocking object
dds_block <- DESeq(object = dds_block, test = 'Wald')

#extract Cook's distance matrix for each gene in each sample
#without blocking factor
cooks_noblock <- assays(dds_noblock)[["cooks"]]
#with blocking factor
cooks_block <- assays(dds_block)[["cooks"]]

#create sample labels
#without blocking factor
sample_labels_noblock <- with(as.data.frame(colData(dds_noblock)), paste0("R", Replicate, "_VD", VD, "_IFN", IFN))
#with blocking factor
sample_labels_block <- with(as.data.frame(colData(dds_block)), paste0("R", Replicate, "_VD", VD, "_IFN", IFN))

#apply labels to Cook's distance matrix
#without blocking factor
colnames(cooks_noblock) <- sample_labels_noblock
#with blocking factor
colnames(cooks_block) <- sample_labels_block

#plot
par(mar=c(8,5,2,2))
#without blocking factor
boxplot(log10(cooks_noblock),
        range = 0,
        las = 2,
        ylim = c(-20, 2),
        names = sample_labels_noblock)
#with blocking factor
boxplot(log10(cooks_block),
        range = 0,
        las = 2,
        ylim = c(-20, 2),
        names = sample_labels_block)

#determine Cook's distance cutoffs (i.e. the thresholds used to flag genes that may influence the DESeq2 model) 
#without blocking factor
m <- ncol(dds_noblock)
p <- ncol(coef(dds_noblock))
cutoff_noblock <- qf(0.99, p, m - p)
cutoff_noblock
#with blocking factor
m <- ncol(dds_block)
p <- ncol(coef(dds_block))
cutoff_block <- qf(0.99, p, m - p)
cutoff_block

#summary of results
#without blocking factor
res_noblock <- results(dds_noblock)
summary(res_noblock)
#with blocking factor
res_block <- results(dds_block)
summary(res_block)

#Cook's distance is asking whether individual genes from replicate 3 have a disproportionate influence on fitted gene-level models
#Cook's distance analysis strengthens the argument that replicate 3 shouldn't be discarded just because it separates in PCA

#################################################################################################################################################################################################################
#Decision: use blocking factor with 3 reps

#### Running DESeq2 #####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)
#The above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

resultsNames(dds) #lists the interaction coefficients

#-------------------------------------------------------------------------------------------------------------------------------------------
#PCA - without accounting for variance caused by replication
#get transformed counts from DESeq2
rld <- rlog(dds, blind = FALSE)  #variance-stabilising transformation
transformed_counts <- as.data.frame(assay(rld))  #extract transformed counts

#perform PCA on the transformed counts
pca_result <- prcomp(t(transformed_counts))  #transpose to have samples as rows

#get the PCA variance explained by each principal component
explained_variance <- summary(pca_result)$importance[2,] * 100  #percent variance explained

#prepare PCA results for plotting by VD-pretreatment and IFN stimulation
pca_data <- data.frame(pca_result$x)  #PCA coordinates
pca_data$replicate <- metadata$Replicate
pca_data$vd <- metadata$VD
pca_data$ifn <- metadata$IFN
#need to create another column that combines VD-pretreatment and IFN stimulation to plot one PCA with all the samples
pca_data$vd_ifn <- with(pca_data,
                        ifelse(vd == "No" & ifn == "No", "Control Monocytes",
                        ifelse(vd == "No" & ifn == "Yes", "Monocytes IFN-\u03B1",
                        ifelse(vd == "Yes" & ifn == "No", "1,25D3 Monocytes",
                        "1,25D3 Monocytes IFN-\u03B1"))))

#plot the PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = vd_ifn, shape = replicate)) +
  geom_point(size = 4) +
  labs(x = paste("PC1: ", round(explained_variance[1], 1), "% variance"),
       y = paste("PC2: ", round(explained_variance[2], 1), "% variance")) +
  theme_minimal() +
  scale_color_manual(values = c("Control Monocytes" = "#DC3977",
                                "Monocytes IFN-\u03B1" = "#A550BB",
                                "1,25D3 Monocytes" = "#7C1D6F",
                                "1,25D3 Monocytes IFN-\u03B1" = "#BCA0DC"),
                     labels = c("Control Monocytes" = "Control Monocytes",
                                "Monocytes IFN-\u03B1" = "Monocytes IFN-\u03B1",
                                "1,25D3 Monocytes" = expression("1,25D"[3]~Monocytes),
                                "1,25D3 Monocytes IFN-\u03B1" = expression("1,25D"[3]~Monocytes~IFN-alpha))) +
  scale_shape_manual(values = c("1" = 16,
                                "2" = 17,
                                "3" = 15)) +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "lightgrey", size = 0.2),
        legend.title = element_blank(),
        text = element_text(size = 24))

##########################__________________________________###########################
#PCA - accounting for variance caused by replication
#get transformed counts from DESeq2
rld <- rlog(dds, blind = FALSE)  #variance-stabilising transformation
rlog_mat <- assay(rld) #transformed counts

#defines the terms & interaction terms whose variance must be accounted for (apart from that due to replicate)
biological_design <- model.matrix(~ IFN*VD, data = colData(dds))

#remove effects of replicate and leaves only the terms & interaction terms whose variance must be accounted for
rlog_blocked <- removeBatchEffect(rlog_mat, batch = colData(dds)$Replicate, design = biological_design)

#perform PCA on the transformed counts
pca_result <- prcomp(t(rlog_blocked), center = TRUE, scale. = FALSE)  #transpose to have samples as rows

#get the PCA variance explained by each principal component
explained_variance <- summary(pca_result)$importance[2,] * 100  #percent variance explained

#prepare PCA results for plotting by VD-pretreatment and IFN stimulation
pca_data <- data.frame(pca_result$x)  #PCA coordinates
pca_data$replicate <- metadata$Replicate
pca_data$vd <- metadata$VD
pca_data$ifn <- metadata$IFN

#need to create another column that combines VD-pretreatment and IFN stimulation to plot one PCA with all the samples
pca_data$vd_ifn <- with(pca_data,
                        ifelse(vd == "No" & ifn == "No", "Control Monocytes",
                               ifelse(vd == "No" & ifn == "Yes", "Monocytes IFN-\u03B1",
                                      ifelse(vd == "Yes" & ifn == "No", "1,25D3 Monocytes",
                                             "1,25D3 Monocytes IFN-\u03B1"))))

#plot the PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = vd_ifn, shape = replicate)) +
  geom_point(size = 4) +
  labs(x = paste("PC1: ", round(explained_variance[1], 1), "% variance"),
       y = paste("PC2: ", round(explained_variance[2], 1), "% variance")) +
  theme_minimal() +
  scale_color_manual(values = c("Control Monocytes" = "#DC3977",
                                "Monocytes IFN-\u03B1" = "#A550BB",
                                "1,25D3 Monocytes" = "#7C1D6F",
                                "1,25D3 Monocytes IFN-\u03B1" = "#BCA0DC"),
                     labels = c("Control Monocytes" = "Control Monocytes",
                                "Monocytes IFN-\u03B1" = "Monocytes IFN-\u03B1",
                                "1,25D3 Monocytes" = expression("1,25D"[3]~Monocytes),
                                "1,25D3 Monocytes IFN-\u03B1" = expression("1,25D"[3]~Monocytes~IFN-alpha))) +
  scale_shape_manual(values = c("1" = 16,
                                "2" = 17,
                                "3" = 15)) +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "lightgrey", size = 0.2),
        legend.title = element_blank(),
        text = element_text(size = 24))

#################################################################################################################################################################################################################
##################Analysis for comparing the non-pretreated, unstimulated monocytes and VD-pretreated, unstimulated monocytes####################################################################################
#################################################################################################################################################################################################################

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, coef = "VD_Yes_vs_No", type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
#write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMonocytes.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMonocytes.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
ctrl_normcount1 <- log10(resdata$V1)
ctrl_normcount2 <- log10(resdata$V2)
ctrl_normcount3 <- log10(resdata$V3)
norm_ctrl <- (ctrl_normcount1+ctrl_normcount2+ctrl_normcount3)/3
vd_normcount4 <- log10(resdata$V7)
vd_normcount5 <- log10(resdata$V8)
vd_normcount6 <- log10(resdata$V9)
norm_vd <- (vd_normcount4+vd_normcount5+vd_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_ctrl, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for Non-pretreated, Unstimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_ctrl[is.finite(norm_ctrl)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_vd, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for VD-pretreated, Unstimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_vd[is.finite(norm_vd)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the pretreated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] >= 10) >= 2 | rowSums(resdata[ , c("V7", "V8", "V9")] >= 10) >= 2, ] #15 790 genes
notexpressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] < 10) >= 2 & rowSums(resdata[ , c("V7", "V8", "V9")] < 10) >= 2, ] #46 479 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj <= 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1,] #341 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "VDEffectMonocytes_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
vd <- read.csv(file.path(analysis_intermediate_dir, "VDEffectMonocytes_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_vd <- vd %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_vd,  file.path(analysis_intermediate_dir, "VDEffectMonocytes_ISGs.csv"), row.names=FALSE)

#There are 2 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#####################################################################################################################
####Analysis for comparing the non-pretreated, unstimulated monocytes and non-pretreated, IFN-stimulated monocytes###
#####################################################################################################################

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, coef = "IFN_Yes_vs_No", type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMonocytes.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMonocytes.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
ctrl_normcount1 <- log10(resdata$V1)
ctrl_normcount2 <- log10(resdata$V2)
ctrl_normcount3 <- log10(resdata$V3)
norm_ctrl <- (ctrl_normcount1+ctrl_normcount2+ctrl_normcount3)/3
ifn_normcount4 <- log10(resdata$V4)
ifn_normcount5 <- log10(resdata$V5)
ifn_normcount6 <- log10(resdata$V6)
norm_ifn <- (ifn_normcount4+ifn_normcount5+ifn_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_ctrl, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for Non-pretreated, Unstimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_ctrl[is.finite(norm_ctrl)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_ifn, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for Non-pretreated, IFN-stimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_ifn[is.finite(norm_ifn)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the stimulated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] >= 10) >= 2 | rowSums(resdata[ , c("V4", "V5", "V6")] >= 10) >= 2, ] #15 813 genes
notexpressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] < 10) >= 2 & rowSums(resdata[ , c("V4", "V5", "V6")] < 10) >= 2, ] #46 456 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "IFNEffectMonocytes_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "IFNEffectMonocytes_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj <= 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1,] #1 015 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMonocytes_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_ifn <- ifn %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_ifn,  file.path(analysis_intermediate_dir, "IFNEffectMonocytes_ISGs.csv"), row.names=FALSE)

#There are 74 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#####################################################################################################################
#####Analysis for comparing the VD-pretreated, unstimulated monocytes and VD-pretreated, IFN-stimulated monocytes####
#####################################################################################################################

#### Importing salmon result files for samples using tximport ####
files = c(file.path(study_salmon_mono_dir, "22160XR-04-01_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-02_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-03_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-07_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-08_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-09_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-04_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-05_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-06_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-10_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-11_S0_L001", "quant.sf"),
          file.path(study_salmon_mono_dir, "22160XR-04-12_S0_L001", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

#### Running DESeq2 #####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)

#The above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

resultsNames(dds) #lists the interaction coefficients

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, contrast = list(c("IFN_Yes_vs_No", "IFNYes.VDYes")), type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
#write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMonocytes.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMonocytes.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
vd_normcount1 <- log10(resdata$V7)
vd_normcount2 <- log10(resdata$V8)
vd_normcount3 <- log10(resdata$V9)
norm_vd <- (vd_normcount1+vd_normcount2+vd_normcount3)/3
vd_ifn_normcount4 <- log10(resdata$V10)
vd_ifn_normcount5 <- log10(resdata$V11)
vd_ifn_normcount6 <- log10(resdata$V12)
norm_vd_ifn <- (vd_ifn_normcount4+vd_ifn_normcount5+vd_ifn_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_vd, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for VD-pretreated, Unstimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_vd[is.finite(norm_vd)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_ifn, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for VD-pretreated, IFN-stimulated Monocytes", xlab = 'log10(Counts)')
boxplot(norm_ifn[is.finite(norm_ifn)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the stimulated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V7", "V8", "V9")] >= 10) >= 2 | rowSums(resdata[ , c("V10", "V11", "V12")] >= 10) >= 2, ] #15 957 genes
notexpressed <- resdata[rowSums(resdata[ , c("V7", "V8", "V9")] < 10) >= 2 & rowSums(resdata[ , c("V10", "V11", "V12")] < 10) >= 2, ] #46 312 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj < 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1, ] #1 019 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
vd_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_vd_ifn <- vd_ifn %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_vd_ifn,  file.path(analysis_intermediate_dir, "IFNEffectinVDMonocytes_ISGs.csv"), row.names=FALSE)

#There are 76 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#####################################################################################################################
###############MDM ANALYSIS (IN THE ABSENCE OF VD-PRETREATMENT) WITH BLOCKING FACTOR FOR REPLICATE###################
#####################################################################################################################

#### Preparation of tximport dataframes ####
#creating a table to pair transcript IDs with corresponding gene IDs
#function to create the tx2gene file
tx2gene_creation = function(gtf_file)
{
  #intaking the .gtf file as binary
  temp1 = txdbmaker::makeTxDbFromGFF(file = gtf_file, format = "gtf")
  #extracting the required information
  temp2 = AnnotationDbi::keys(x = temp1,
                              keytype = 'TXNAME')
  #selecting the required information
  temp = AnnotationDbi::select(temp1,
                               keys = temp2,
                               columns = 'GENEID',
                               keytype = 'TXNAME')
  return(temp)
}

#running the function to create tx2gene file
tx2gene = tx2gene_creation(annotation_gtf)

#### Importing salmon result files for samples using tximport ####
files = c(file.path(study_salmon_mdm_dir, "22160XR-04-13_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-14_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-15_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-19_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-20_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-21_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-16_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-17_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-18_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-22_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-23_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-24_S0_L001", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

############################################################################################################################################################3
################### Cook's distance - is determined for each gene in each sample (Is there a sample whose count for any particular gene has an unusually large influence on the fitted negative-binomial model?) #######################################
#importing the gene count matrix into DESeq2 format
#without blocking object
dds_noblock <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                        colData = metadata,
                                        design = ~ IFN*VD)
#with blocking object
dds_block <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                      colData = metadata,
                                      design = ~ Replicate + IFN*VD)

#running the differential expression analysis
#without blocking object
dds_noblock <- DESeq(object = dds_noblock, test = 'Wald')
#with blocking object
dds_block <- DESeq(object = dds_block, test = 'Wald')

#extract Cook's distance matrix for each gene in each sample
#without blocking factor
cooks_noblock <- assays(dds_noblock)[["cooks"]]
#with blocking factor
cooks_block <- assays(dds_block)[["cooks"]]

#create sample labels
#without blocking factor
sample_labels_noblock <- with(as.data.frame(colData(dds_noblock)), paste0("R", Replicate, "_VD", VD, "_IFN", IFN))
#with blocking factor
sample_labels_block <- with(as.data.frame(colData(dds_block)), paste0("R", Replicate, "_VD", VD, "_IFN", IFN))

#apply labels to Cook's distance matrix
#without blocking factor
colnames(cooks_noblock) <- sample_labels_noblock
#with blocking factor
colnames(cooks_block) <- sample_labels_block

#plot
par(mar=c(8,5,2,2))
#without blocking factor
boxplot(log10(cooks_noblock),
        range = 0,
        las = 2,
        ylim = c(-20, 2),
        names = sample_labels_noblock)
#with blocking factor
boxplot(log10(cooks_block),
        range = 0,
        las = 2,
        ylim = c(-20, 2),
        names = sample_labels_block)

#determine Cook's distance cutoffs (i.e. the thresholds used to flag genes that may influence the DESeq2 model) 
#without blocking factor
m <- ncol(dds_noblock)
p <- ncol(coef(dds_noblock))
cutoff_noblock <- qf(0.99, p, m - p)
cutoff_noblock
#with blocking factor
m <- ncol(dds_block)
p <- ncol(coef(dds_block))
cutoff_block <- qf(0.99, p, m - p)
cutoff_block

#summary of results
#without blocking factor
res_noblock <- results(dds_noblock)
summary(res_noblock)
#with blocking factor
res_block <- results(dds_block)
summary(res_block)

#Cook's distance is asking whether individual genes from replicate 3 have a disproportionate influence on fitted gene-level models
#Cook's distance analysis strengthens the argument that replicate 3 shouldn't be discarded just because it separates in PCA
#################################################################################################################################################################################################################
#Decision: use blocking factor with 3 reps
#### Running DESeq2 #####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)
#The above design is mathematically equivalent to design = ~ Replicate + IFN + VD + IFN:VD

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

resultsNames(dds) #lists the interaction coefficients

#PCA - wihtout accounting for variance caused by replication
#get transformed counts from DESeq2
rld <- rlog(dds, blind = FALSE)  #variance-stabilising transformation
transformed_counts <- as.data.frame(assay(rld))  #extract transformed counts

#perform PCA on the transformed counts
pca_result <- prcomp(t(transformed_counts))  #transpose to have samples as rows

#get the PCA variance explained by each principal component
explained_variance <- summary(pca_result)$importance[2,] * 100  #percent variance explained

#prepare PCA results for plotting by VD-pretreatment and IFN stimulation
pca_data <- data.frame(pca_result$x)  #PCA coordinates
pca_data$replicate <- metadata$Replicate
pca_data$vd <- metadata$VD
pca_data$ifn <- metadata$IFN
#need to create another column that combines VD-pretreatment and IFN stimulation to plot one PCA with all the samples
pca_data$vd_ifn <- with(pca_data,
                        ifelse(vd == "No" & ifn == "No", "Control MDMs",
                        ifelse(vd == "No" & ifn == "Yes", "MDMs IFN-\u03B1",
                        ifelse(vd == "Yes" & ifn == "No", "1,25D3 MDMs",
                        "1,25D3 MDMs IFN-\u03B1"))))

#plot the PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = vd_ifn, shape = replicate)) +
  geom_point(size = 4) +
  labs(x = paste("PC1: ", round(explained_variance[1], 1), "% variance"),
       y = paste("PC2: ", round(explained_variance[2], 1), "% variance")) +
  theme_minimal() +
  scale_color_manual(values = c("Control MDMs" = "#D6EAF8",
                                "MDMs IFN-\u03B1" = "#14183d",
                                "1,25D3 MDMs" = "#045275",
                                "1,25D3 MDMs IFN-\u03B1" = "#5AA2F6"),
                     labels = c("Control MDMs" = "Control MDMs",
                                "MDMs IFN-\u03B1" = "MDMs IFN-\u03B1",
                                "1,25D3 MDMs" = expression("1,25D"[3]~MDMs),
                                "1,25D3 MDMs IFN-\u03B1" = expression("1,25D"[3]~MDMs~IFN-alpha))) +
  scale_shape_manual(values = c("1" = 16,
                                "2" = 17,
                                "3" = 15)) +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "lightgrey", size = 0.2),
        legend.title = element_blank(),
        text = element_text(size = 24))
##########################__________________________________###########################
#PCA - accounting for variance caused by replication
#get transformed counts from DESeq2
rld <- rlog(dds, blind = FALSE)  #variance-stabilising transformation
rlog_mat <- assay(rld) #transformed counts

#defines the terms & interaction terms whose variance must be accounted for (apart from that due to replicate)
biological_design <- model.matrix(~ IFN*VD, data = colData(dds))

#remove effects of replicate and leaves only the terms & interaction terms whose variance must be accounted for
rlog_blocked <- removeBatchEffect(rlog_mat, batch = colData(dds)$Replicate, design = biological_design)

#perform PCA on the transformed counts
pca_result <- prcomp(t(rlog_blocked), center = TRUE, scale. = FALSE)  #transpose to have samples as rows

#get the PCA variance explained by each principal component
explained_variance <- summary(pca_result)$importance[2,] * 100  #percent variance explained

#prepare PCA results for plotting by VD-pretreatment and IFN stimulation
pca_data <- data.frame(pca_result$x)  #PCA coordinates
pca_data$replicate <- metadata$Replicate
pca_data$vd <- metadata$VD
pca_data$ifn <- metadata$IFN
#need to create another column that combines VD-pretreatment and IFN stimulation to plot one PCA with all the samples
pca_data$vd_ifn <- with(pca_data,
                        ifelse(vd == "No" & ifn == "No", "Control MDMs",
                               ifelse(vd == "No" & ifn == "Yes", "MDMs IFN-\u03B1",
                                      ifelse(vd == "Yes" & ifn == "No", "1,25D3 MDMs",
                                             "1,25D3 MDMs IFN-\u03B1"))))

#plot the PCA
ggplot(pca_data, aes(x = PC1, y = PC2, color = vd_ifn, shape = replicate)) +
  geom_point(size = 4) +
  labs(x = paste("PC1: ", round(explained_variance[1], 1), "% variance"),
       y = paste("PC2: ", round(explained_variance[2], 1), "% variance")) +
  theme_minimal() +
  scale_color_manual(values = c("Control MDMs" = "#D6EAF8",
                                "MDMs IFN-\u03B1" = "#14183d",
                                "1,25D3 MDMs" = "#045275",
                                "1,25D3 MDMs IFN-\u03B1" = "#5AA2F6"),
                     labels = c("Control MDMs" = "Control MDMs",
                                "MDMs IFN-\u03B1" = "MDMs IFN-\u03B1",
                                "1,25D3 MDMs" = expression("1,25D"[3]~MDMs),
                                "1,25D3 MDMs IFN-\u03B1" = expression("1,25D"[3]~MDMs~IFN-alpha))) +
  scale_shape_manual(values = c("1" = 16,
                                "2" = 17,
                                "3" = 15)) +
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "lightgrey", size = 0.2),
        legend.title = element_blank(),
        text = element_text(size = 24))

###############################################################################################################
#####Analysis for comparing the non-pretreated, unstimulated MDMs and VD-pretreated, unstimulated MDMs#########
###############################################################################################################

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, coef = "VD_Yes_vs_No", type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
#write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMDMs.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsVDEffectMDMs.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
ctrl_normcount1 <- log10(resdata$V1)
ctrl_normcount2 <- log10(resdata$V2)
ctrl_normcount3 <- log10(resdata$V3)
norm_ctrl <- (ctrl_normcount1+ctrl_normcount2+ctrl_normcount3)/3
vd_normcount4 <- log10(resdata$V7)
vd_normcount5 <- log10(resdata$V8)
vd_normcount6 <- log10(resdata$V9)
norm_vd <- (vd_normcount4+vd_normcount5+vd_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_ctrl, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for Non-pretreated, Unstimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_ctrl[is.finite(norm_ctrl)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_vd, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for VD-pretreated, Unstimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_vd[is.finite(norm_vd)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the stimulated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] >= 10) >= 2 | rowSums(resdata[ , c("V7", "V8", "V9")] >= 10) >= 2, ] #15 627 genes
notexpressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] < 10) >= 2 & rowSums(resdata[ , c("V7", "V8", "V9")] < 10) >= 2, ] #46 642 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "VDEffectMDMs_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "VDEffectMDMs_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj <= 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1,] #490 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "VDEffectMDMs_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
vd <- read.csv(file.path(analysis_intermediate_dir, "VDEffectMDMs_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_vd <- vd %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_vd,  file.path(analysis_intermediate_dir, "VDEffectMDMs_ISGs.csv"), row.names=FALSE)

#There are 5 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#####################################################################################################################
#####Analysis for comparing the non-pretreated, unstimulated MDMs and non-pretreated, IFN-stimulated MDMs############
#####################################################################################################################

#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, coef = "IFN_Yes_vs_No", type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

#### Adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
#write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMDMs.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectMDMs.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
ctrl_normcount1 <- log10(resdata$V1)
ctrl_normcount2 <- log10(resdata$V2)
ctrl_normcount3 <- log10(resdata$V3)
norm_ctrl <- (ctrl_normcount1+ctrl_normcount2+ctrl_normcount3)/3
ifn_normcount4 <- log10(resdata$V4)
ifn_normcount5 <- log10(resdata$V5)
ifn_normcount6 <- log10(resdata$V6)
norm_ifn <- (ifn_normcount4+ifn_normcount5+ifn_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_ctrl, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for Non-pretreated, Unstimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_ctrl[is.finite(norm_ctrl)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_ifn, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for Non-pretreated, IFN-stimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_ifn[is.finite(norm_ifn)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the stimulated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] >= 10) >= 2 | rowSums(resdata[ , c("V4", "V5", "V6")] >= 10) >= 2, ] #15 379 genes
notexpressed <- resdata[rowSums(resdata[ , c("V1", "V2", "V3")] < 10) >= 2 & rowSums(resdata[ , c("V4", "V5", "V6")] < 10) >= 2, ] #46 890 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "IFNEffectMDMs_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "IFNEffectMDMs_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj <= 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1,] #1 111 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectMDMs_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_ifn <- ifn %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_ifn,  file.path(analysis_intermediate_dir, "IFNEffectMDMs_ISGs.csv"), row.names=FALSE)

#There are 71 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#####################################################################################################################
#################### MDM ANALYSIS (IN THE PRESENCE OF VD-PRETREATMENT) WITH BLOCKING FACTOR FOR REPLICATE ###########
#####################################################################################################################

####preparation of tximport data frames####
#creating a table to pair transcript IDs with corresponding gene IDs
#function to create the tx2gene file
tx2gene_creation = function(gtf_file)
{
  #intaking the .gtf file as binary
  temp1 = txdbmaker::makeTxDbFromGFF(file = gtf_file, format = "gtf")
  #extracting the required information
  temp2 = AnnotationDbi::keys(x = temp1,
                              keytype = 'TXNAME')
  #selecting the required information
  temp = AnnotationDbi::select(temp1,
                               keys = temp2,
                               columns = 'GENEID',
                               keytype = 'TXNAME')
  return(temp)
}

#running the function to create tx2gene file
tx2gene = tx2gene_creation(annotation_gtf)

#### Importing salmon result files for samples using tximport ####
files = c(file.path(study_salmon_mdm_dir, "22160XR-04-13_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-14_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-15_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-19_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-20_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-21_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-16_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-17_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-18_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-22_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-23_S0_L001", "quant.sf"),
          file.path(study_salmon_mdm_dir, "22160XR-04-24_S0_L001", "quant.sf"))

#importing files into tximport and collapsing transcript counts to gene counts
txi.salmon <- tximport(files = files,
                       type = "salmon",
                       txOut = FALSE,
                       tx2gene = tx2gene)

#combining the metainfo with the tximport results
rownames(metadata) <- colnames(txi.salmon$counts) 
remove(files)

####running DESeq2#####
#importing the gene count matrix into DESeq2 format
dds <- DESeqDataSetFromTximport(txi = txi.salmon, 
                                colData = metadata,
                                design = ~ Replicate + IFN*VD)

#running the differential expression analysis 
dds <- DESeq(object = dds, test = 'Wald')

resultsNames(dds) #lists the interaction coefficients

#####Analysis for comparing the VD-pretreated, unstimulated monocytes and VD-pretreated, IFN-stimulated monocytes
#getting the results out of DEseq2 and shrinking some high L2FC for lowly expressed genes
result = lfcShrink(dds, contrast = list(c("IFN_Yes_vs_No", "IFNYes.VDYes")), type = "ashr")

#Cook's distance check after shrinkage (look for outliers = 0)#
res <- result
summary(res)
##############################################################

####adding annotation to DESeq2 results #####
gene_annot <- function(result = result,dds = dds,gtf_file) {
  
  #create an ID to symbol conversion table
  gtf_file <- rtracklayer::import(gtf_file)
  gtf_file <- as.data.frame(gtf_file)
  gtf_file <- unique(gtf_file[,c("gene_id","gene_name")])
  
  #merge all important information into single object
  res <- merge(as.data.frame(result),
               as.data.frame(counts(dds,normalized=TRUE)),
               by = "row.names",
               sort = FALSE)
  #merge gene symbol with gene id
  res <- merge(x = res,
               y = gtf_file,
               by.x = "Row.names",
               by.y = "gene_id")
  
  # Getting gene stable version number
  res$Row.names <- gsub("(ENSG[0-9]+)\\.[0-9]+", "\\1",res$Row.names) 
  
  return(res)
}

#adding the gene names to each of the gene IDs
resdata = gene_annot(result = result, dds = dds, gtf_file = annotation_gtf)

#create an Excel file of annotated DESeq2 results 
#write.csv(resdata,  file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMDMs.csv"), row.names=FALSE)
#resdata <- read.csv(file.path(analysis_intermediate_dir, "AnnotatedDESeq2ResultsIFNEffectinVDMDMs.csv"))

#####################FILTERING STEP#################################################
#plotting the normalised count distributions to determine where to cutoff data
vd_normcount1 <- log10(resdata$V7)
vd_normcount2 <- log10(resdata$V8)
vd_normcount3 <- log10(resdata$V9)
norm_vd <- (vd_normcount1+vd_normcount2+vd_normcount3)/3
vd_ifn_normcount4 <- log10(resdata$V10)
vd_ifn_normcount5 <- log10(resdata$V11)
vd_ifn_normcount6 <- log10(resdata$V12)
norm_vd_ifn <- (vd_ifn_normcount4+vd_ifn_normcount5+vd_ifn_normcount6)/3

#set up a plot area with a 2x1 layout (two rows, one column) so a boxplot can be plotted below the histogram
par(mfrow = c(2, 1))
hist(norm_vd, breaks = 100, col = 'darkseagreen3', main = "Average Normalised Count Distribution for VD-pretreated, Unstimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_vd[is.finite(norm_vd)], horizontal = TRUE, col = 'darkseagreen3', xlab = 'log10(Counts)', outline = FALSE)
hist(norm_ifn, breaks = 100, col = 'pink', main = "Average Normalised Count Distribution for VD-pretreated, IFN-stimulated MDMs", xlab = 'log10(Counts)')
boxplot(norm_ifn[is.finite(norm_ifn)], horizontal = TRUE, col = 'pink', xlab = 'log10(Counts)', outline = FALSE)
####################################################################################

#from the average normalised count plots for the control and stimulated samples, using a normalised count cutoff of log10(1) = 10 would be appropriate
#this would mean that if a gene has a count of lower than 10 in two or more control columns and in two or more of the stimulated columns, it would be considered as "not expressed"
expressed <- resdata[rowSums(resdata[ , c("V7", "V8", "V9")] >= 10) >= 2 | rowSums(resdata[ , c("V10", "V11", "V12")] >= 10) >= 2, ] #15 968 genes
notexpressed <- resdata[rowSums(resdata[ , c("V7", "V8", "V9")] < 10) >= 2 & rowSums(resdata[ , c("V10", "V11", "V12")] < 10) >= 2, ] #46 301 genes

#save the tables to Excel files
#write.csv(expressed,  file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_Expressed.csv"), row.names=FALSE)
#write.csv(notexpressed,  file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_NotExpressed.csv"), row.names=FALSE)

#DEGs (p.adj <= 0.05 and absolute log2fc >1)
sig <- expressed[!is.na(expressed$padj) & expressed$padj <= 0.05 & abs(expressed$log2FoldChange) > 1,] #1 653 DEGs

#create Excel file with all DEGs
#write.csv(sig,  file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"), row.names=FALSE)

############## summary table - quick check ###################################
#sig <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"))

summary_stats <- data.frame(Category = c("Upregulated", "Downregulated", "Total DEGs"),
                            Count = c(sum(sig$padj <= 0.05 & sig$log2FoldChange > 1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & sig$log2FoldChange < -1, na.rm = TRUE),
                                      sum(sig$padj <= 0.05 & abs(sig$log2FoldChange) > 1, na.rm = TRUE)))

#####################################################################################################################
#How many DEGs are ISGs? What are they and what are their log2FCs?
#read in DEG list
vd_ifn <- read.csv(file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_DEGs.csv"))

#get the genes in the Hallmark Interferon Alpha Response
hallmark_ifn <- msigdbr(species = "Homo sapiens", category = "H") %>%
  filter(gs_name == "HALLMARK_INTERFERON_ALPHA_RESPONSE") %>%
  pull(gene_symbol) %>%
  unique()

#use hallmark IFN gene list to filter DEG list
isg_vd_ifn <- vd_ifn %>% filter(gene_name %in% hallmark_ifn)

#create Excel file with the ISGs
#write.csv(isg_vd_ifn,  file.path(analysis_intermediate_dir, "IFNEffectinVDMDMs_ISGs.csv"), row.names=FALSE)

#There are 83 ISGs HALLMARK_INTERFERON_ALPHA_RESPONSE within the DEG list

#________________________________________________________________________________________________________________________________________________________