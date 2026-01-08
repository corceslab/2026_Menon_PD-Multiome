batchs <- list.files()
no_work <- c()
base_dir <- "/gladstone/corces/lab/users/smenon/Sequencing/April_May2024/Merged_Files/"
all_names <- c()
all_files <- c()
new_names <- c()
for(batch in batchs){
  files <- list.files(path = batch)
  new_dir <- paste0(base_dir, batch)
  all_files <- c(all_files, paste0(new_dir, "/", files))
  samples <- gsub("_S1_L001_.._001.fastq.gz", "", files)
  L = length(samples)
  sample_names<-str_split(files, "_", n = Inf, simplify = FALSE)
  atac_samples<-c()
  for (i in 1:L){
    if (length(sample_names[[i]]) == 15){
      prefix <- paste(sample_names[[i]][1:6], collapse = '_')
      suffix <- paste(tail(sample_names[[i]], 2),collapse = "_")
      atac_samples<-c(atac_samples,paste0(prefix, "_S1_L001_", suffix))
    }
    else{
      prefix <- paste(sample_names[[i]][1:4], collapse = '_')
      suffix <- paste(tail(sample_names[[i]], 2),collapse = "_")
      atac_samples<-c(atac_samples,paste0(prefix, "_S1_L001_", suffix))
    }
  }
  new_names <- c(new_names, paste0(new_dir, "/", atac_samples))
  
  
  atac_samp <- unique(samples[grepl("ATAC", samples)])
  rna_samp <- unique(samples[grepl("RNA", samples)])
  
  true_names = sum(str_split(atac_samp, pattern = "_", simplify = T)[,4] == str_split(rna_samp, pattern = "_", simplify = T)[,4])
  if(true_names != length(atac_samp)){
    no_work <- c(batch, no_work)
  }
  
  L = length(atac_samp)
  for (i in 1:L){
    df <- data.frame(fastqs = c(paste0(base_dir,batch,"/"), paste0(base_dir,batch,"/")),
                     sample = c(rna_samp[i], atac_samp[i]),
                     library_type = c("Gene Expression","Chromatin Accessibility")
    )
    #print(df)
    filename<-paste0("/gladstone/corces/lab/users/smenon/2311_PPG/CSV/",atac_samp[i],".csv")
    write.csv(df,filename, row.names = FALSE, quote = FALSE)
  }
  
  all_names <- c(all_names, atac_samp)
}

#file.rename(all_files,new_names)



}