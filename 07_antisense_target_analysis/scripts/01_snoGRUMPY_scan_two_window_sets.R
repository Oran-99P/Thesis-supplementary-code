#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Biostrings)
  library(rtracklayer)
  library(readxl)
  library(openxlsx)
  library(GenomicRanges)
  library(IRanges)
  library(S4Vectors)
  library(dplyr)
})

# =========================================================
# FILES
# =========================================================

base_folder <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense"

input_xlsx <- file.path(
  base_folder,
  "M15_vs_OE_sig_genes.xlsx"
)

genome_fasta_path <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Gumpy_BIU_PCF/OE PCF vs mut/DESeq2_results_mutants_vsWT-Oct25/Results_OE+mut15/TriTrypDB-68_TbruceiTREU927_Genome.fasta"

bed_path <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Gumpy_BIU_PCF/OE PCF vs mut/DESeq2_results_mutants_vsWT-Oct25/Results_OE+mut15/genes_v68.sorted.bed"

gff_path <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Gumpy_BIU_PCF/OE PCF vs mut/DESeq2_results_mutants_vsWT-Oct25/Results_OE+mut15/TriTrypDB_mRNAonly.gff3"

deltaG_mapping_file <- "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/anti sense PCF BSF/BSF PCF/RNAduplex_deltaG_mapping.xlsx"


# =========================================================
# snoGRUMPY
# =========================================================

snoGRUMPY <- "GCACGTGATGAGAGTATGTTCTTTCTATATACTGATTTGTCCATTGAAGTACACAGATACATATTCATAGACTGTCGTTTCCCTGACC"

window_size <- 9
allow_wobble <- TRUE
max_mismatch <- 0


# =========================================================
# HELPERS
# =========================================================

stop_if_missing <- function(path){
  
  if(!file.exists(path)){
    stop("Missing file: ",path)
  }
  
}

allowed_pair <- function(a,b,allow_wobble=TRUE){
  
  wc <-
    (a=="A"&b=="T") |
    (a=="T"&b=="A") |
    (a=="G"&b=="C") |
    (a=="C"&b=="G")
  
  if(!allow_wobble){
    return(wc)
  }
  
  wob <-
    (a=="G"&b=="T") |
    (a=="T"&b=="G")
  
  wc | wob
  
}


create_windows <- function(
    seq_string,
    start_pos,
    end_pos,
    width=9
){
  
  region_seq <-
    substr(
      seq_string,
      start_pos,
      end_pos
    )
  
  out <- list()
  
  idx <- 1
  
  for(i in 1:(nchar(region_seq)-width+1)){
    
    win_seq <-
      substr(
        region_seq,
        i,
        i+width-1
      )
    
    genomic_start <-
      start_pos+i-1
    
    genomic_end <-
      genomic_start+width-1
    
    out[[idx]] <-
      data.frame(
        
        Antisense_window_start_end=
          paste0(
            genomic_start,
            "-",
            genomic_end
          ),
        
        Antisense_RNA_5to3=
          chartr(
            "T",
            "U",
            win_seq
          ),
        
        stringsAsFactors=FALSE
      )
    
    idx <- idx+1
    
  }
  
  do.call(
    rbind,
    out
  )
  
}



annotate_hits_with_utr <- function(
    hits_df,
    utr_gr
){
  
  if(nrow(hits_df)==0){
    
    hits_df$Hit_in_UTR <- logical(0)
    
    hits_df$UTR_type <- character(0)
    
    return(hits_df)
    
  }
  
  
  hit_gr <- GRanges(
    
    seqnames=
      hits_df$Chr,
    
    ranges=
      IRanges(
        
        start=
          hits_df$HIT_genomic_coordinate_start,
        
        end=
          hits_df$HIT_genomic_coordinate_end
        
      ),
    
    strand=
      hits_df$Strand
    
  )
  
  
  ov <- findOverlaps(
    hit_gr,
    utr_gr,
    ignore.strand=FALSE
  )
  
  
  hits_df$Hit_in_UTR <- FALSE
  hits_df$UTR_type <- NA
  
  
  if(length(ov)>0){
    
    qh <- queryHits(ov)
    
    sh <- subjectHits(ov)
    
    hits_df$Hit_in_UTR[qh] <- TRUE
    
    hits_df$UTR_type[qh] <-
      mcols(utr_gr)$UTR_type[sh]
    
  }
  
  hits_df
  
}



# =========================================================
# WINDOWS
# =========================================================

window_sets <- list(
  
  regions_12_31_and_58_82=list(
    
    folder="regions_12_31_and_58_82",
    
    windows=rbind(
      
      create_windows(
        snoGRUMPY,
        12,
        31,
        window_size
      ),
      
      create_windows(
        snoGRUMPY,
        58,
        82,
        window_size
      )
      
    )
    
  ),
  
  regions_12_31_and_36_82=list(
    
    folder="regions_12_31_and_36_82",
    
    windows=rbind(
      
      create_windows(
        snoGRUMPY,
        12,
        31,
        window_size
      ),
      
      create_windows(
        snoGRUMPY,
        36,
        82,
        window_size
      )
      
    )
    
  )
  
)



# =========================================================
# LOAD
# =========================================================

genome <- readDNAStringSet(
  genome_fasta_path
)

names(genome)<-
  sapply(
    strsplit(
      names(genome),
      " "
    ),
    `[`,
    1
  )


gr_genes <-
  import(
    bed_path,
    format="BED"
  )

gff <-
  import(
    gff_path
  )


utr_gr <-
  gff[
    gff$type %in%
      c(
        "five_prime_UTR",
        "three_prime_UTR"
      )
  ]


mcols(utr_gr)$UTR_type <-
  
  ifelse(
    
    utr_gr$type==
      "five_prime_UTR",
    
    "5UTR",
    
    "3UTR"
    
  )



genes_df <-
  read_xlsx(
    input_xlsx
  )

genes_df$gene<-
  as.character(
    genes_df$gene
  )

genes_df$Annotation<-
  as.character(
    genes_df$Annotation
  )


deltaG_map<-
  read.xlsx(
    deltaG_mapping_file
  )



# =========================================================
# MAIN
# =========================================================

for(run_name in names(window_sets)){
  
  cat(
    "\nRUN:",
    run_name,
    "\n"
  )
  
  out_folder <-
    file.path(
      base_folder,
      window_sets[[run_name]]$folder
    )
  
  dir.create(
    out_folder,
    showWarnings=FALSE,
    recursive=TRUE
  )
  
  
  antisense_windows <-
    window_sets[[run_name]]$windows
  
  
  all_hits <- list()
  
  global_i <- 1
  
  
  for(g in seq_len(nrow(genes_df))){
    
    gene_id <-
      genes_df$gene[g]
    
    annotation <-
      genes_df$Annotation[g]
    
    
    cat(
      "Processing:",
      gene_id,
      "\n"
    )
    
    
    idx <- which(
      mcols(
        gr_genes
      )$name==gene_id
    )
    
    
    if(length(idx)==0){
      
      next
      
    }
    
    
    gr <- gr_genes[idx[1]]
    
    
    chr <-
      as.character(
        seqnames(gr)
      )
    
    gstart<-
      as.integer(
        start(gr)
      )
    
    gend<-
      as.integer(
        end(gr)
      )
    
    strand_gene<-
      as.character(
        strand(gr)
      )
    
    
    chr_seq<-
      genome[[chr]]
    
    
    dna <- subseq(
      chr_seq,
      start=gstart,
      end=gend
    )
    
    
    if(strand_gene=="-"){
      
      dna<-
        reverseComplement(
          dna
        )
      
    }
    
    
    gene_str<-
      toupper(
        as.character(
          dna
        )
      )
    
    
    for(w in seq_len(
      nrow(
        antisense_windows
      )
    )){
      
      antisense_window <-
        antisense_windows$
        Antisense_RNA_5to3[w]
      
      
      antisense_name <-
        antisense_windows$
        Antisense_window_start_end[w]
      
      
      antisense_dna <-
        
        toupper(
          
          chartr(
            "U",
            "T",
            antisense_window
          )
          
        )
      
      
      hit_len<-
        nchar(
          antisense_dna
        )
      
      
      antisense_rev<-
        
        rev(
          
          strsplit(
            antisense_dna,
            ""
          )[[1]]
          
        )
      
      
      
      for(pos in 1:
          (nchar(gene_str)-hit_len+1)){
        
        
        gene_sub <-
          substr(
            gene_str,
            pos,
            pos+hit_len-1
          )
        
        
        gene_chars<-
          strsplit(
            gene_sub,
            ""
          )[[1]]
        
        
        mismatches <- 0
        
        
        for(k in seq_len(hit_len)){
          
          
          if(
            
            !allowed_pair(
              
              antisense_rev[k],
              
              gene_chars[k],
              
              allow_wobble
              
            )
            
          ){
            
            mismatches<-
              mismatches+1
            
            
            if(
              mismatches>
              max_mismatch
            ){
              
              break
              
            }
            
          }
          
        }
        
        
        if(
          mismatches>0
        ){
          
          next
          
        }
        
        
        gene_rel_start <- pos
        
        gene_rel_end <-
          pos+hit_len-1
        
        
        if(
          strand_gene=="+"
        ){
          
          genome_start <-
            gstart+
            gene_rel_start-1
          
          genome_end <-
            gstart+
            gene_rel_end-1
          
        }else{
          
          genome_end <-
            gend-
            (gene_rel_start-1)
          
          genome_start <-
            gend-
            (gene_rel_end-1)
          
        }
        
        
        all_hits[[global_i]]<-
          
          data.frame(
            
            gene=gene_id,
            
            Annotation=annotation,
            
            Chr=chr,
            
            Strand=
              strand_gene,
            
            Antisense_window_start_end=
              antisense_name,
            
            Antisense_RNA_5to3=
              antisense_window,
            
            Matched_antisense_subseq_5to3=
              antisense_window,
            
            Gene_subseq=
              gene_sub,
            
            HIT_gene_coordinate_start=
              gene_rel_start,
            
            HIT_gene_coordinate_end=
              gene_rel_end,
            
            HIT_genomic_coordinate_start=
              genome_start,
            
            HIT_genomic_coordinate_end=
              genome_end,
            
            HIT_genomic_coordinate_range=
              
              paste0(
                chr,
                ":",
                genome_start,
                "-",
                genome_end
              ),
            
            stringsAsFactors=FALSE
            
          )
        
        global_i <- global_i+1
        
      }
      
    }
    
  }
  
  
  hits_df <- bind_rows(
    all_hits
  )
  
  hits_df <-
    annotate_hits_with_utr(
      hits_df,
      utr_gr
    )
  
  
  hits_df$Region_type <-
    
    ifelse(
      
      hits_df$Hit_in_UTR==TRUE &
        hits_df$UTR_type=="3UTR",
      
      "3UTR",
      
      ifelse(
        
        hits_df$Hit_in_UTR==TRUE &
          hits_df$UTR_type=="5UTR",
        
        "5UTR",
        
        "CDS"
        
      )
      
    )
  
  
  hits_df <-
    
    left_join(
      
      hits_df,
      
      genes_df,
      
      by=c(
        "gene",
        "Annotation"
      )
      
    )
  
  
  
  hits_df <-
    
    hits_df %>%
    
    select(
      
      gene,
      
      Annotation,
      
      OEvsM15,
      
      OEvsM15_log2FoldChange,
      
      OEvsM15_FC,
      
      Chr,
      Strand,
      
      Antisense_window_start_end,
      Antisense_RNA_5to3,
      Matched_antisense_subseq_5to3,
      
      Gene_subseq,
      
      HIT_gene_coordinate_start,
      HIT_gene_coordinate_end,
      
      HIT_genomic_coordinate_start,
      HIT_genomic_coordinate_end,
      
      HIT_genomic_coordinate_range,
      
      Hit_in_UTR,
      UTR_type,
      Region_type
      
    )
  
  
  
  output_xlsx<-
    
    file.path(
      
      out_folder,
      
      paste0(
        "snoGRUMPY_",
        run_name,
        "_9of9_windows_hits.xlsx"
      )
      
    )
  
  
  write.xlsx(
    hits_df,
    output_xlsx,
    overwrite=TRUE
  )
  
  cat(
    "\nDONE\n"
  )
  
  cat(
    output_xlsx,
    "\n"
  )
  
  # =========================================================
  # BUILD UNIQUE RNAduplex INPUT
  # =========================================================
  
  duplex_pairs <-
    
    hits_df %>%
    
    select(
      
      Antisense_RNA_5to3,
      
      Gene_subseq
      
    ) %>%
    
    distinct()
  
  
  
  duplex_lines <- c()
  
  
  for(i in seq_len(
    nrow(duplex_pairs)
  )){
    
    duplex_lines <- c(
      
      duplex_lines,
      
      duplex_pairs$
        Antisense_RNA_5to3[i],
      
      duplex_pairs$
        Gene_subseq[i]
      
    )
    
  }
  
  
  
  duplex_txt <-
    
    file.path(
      
      out_folder,
      
      paste0(
        
        "snoGRUMPY_",
        
        run_name,
        
        "_RNAduplex_input.txt"
        
      )
      
    )
  
  
  
  writeLines(
    
    duplex_lines,
    
    duplex_txt
    
  )
  
  
  
  cat(
    "RNAduplex input saved\n"
  )
  
  cat(
    duplex_txt,
    "\n"
  )
}