#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  
  library(openxlsx)
  library(dplyr)
  library(stringr)
  
})

# =====================================================
# BASE
# =====================================================

base_folder <-
  
  "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense"


input_txt <-
  
  "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense/regions_12_31_and_36_82/snoGRUMPY_OEvsM15_RNAduplex_input.txt"


duplex_output <-
  
  "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense/regions_12_31_and_36_82/RNAduplex_OEvsM15_output.txt"



mapping_xlsx <-
  
  "C:/Users/p8ora/OneDrive/שולחן העבודה/bioinformatics/שנה ד/Labbing/Grumpy/Grumpy_WIS_BSF/OE vs M15/anti_sense/regions_12_31_and_36_82/RNAduplex_deltaG_mapping.xlsx"



runs <- c(
  
  "regions_12_31_and_58_82",
  
  "regions_12_31_and_36_82"
  
)



# =====================================================
# READ INPUT PAIRS
# =====================================================

seq_lines <-
  
  readLines(input_txt)



antisense <-
  
  seq_lines[
    seq(
      1,
      length(seq_lines),
      2
    )
  ]



targets <-
  
  seq_lines[
    seq(
      2,
      length(seq_lines),
      2
    )
  ]



# =====================================================
# READ RNAduplex OUTPUT
# =====================================================

duplex_lines <-
  
  readLines(
    duplex_output
  )



deltaG <-
  
  str_extract(
    
    duplex_lines,
    
    "\\(-?[0-9\\. ]+\\)"
    
  )



deltaG <-
  
  gsub(
    "\\(",
    "",
    deltaG
  )


deltaG <-
  
  gsub(
    "\\)",
    "",
    deltaG
  )



deltaG <-
  
  as.numeric(
    trimws(deltaG)
  )



# =====================================================
# BUILD MAPPING
# =====================================================

mapping_df <-
  
  data.frame(
    
    Antisense_RNA_5to3=
      antisense,
    
    Gene_subseq=
      targets,
    
    deltaG=
      deltaG,
    
    stringsAsFactors=FALSE
    
  )



mapping_df <-
  
  mapping_df %>%
  
  distinct()



write.xlsx(
  
  mapping_df,
  
  mapping_xlsx,
  
  overwrite=TRUE
  
)


cat(
  "mapping created\n"
)



# =====================================================
# INSERT INTO HITS
# =====================================================

for(run in runs){
  
  cat(
    "\nPROCESSING:",
    run,
    "\n"
  )
  
  
  folder <-
    
    file.path(
      base_folder,
      run
    )
  
  
  
  hits_xlsx <-
    
    file.path(
      
      folder,
      
      paste0(
        
        "snoGRUMPY_",
        run,
        "_9of9_windows_hits.xlsx"
        
      )
      
    )
  
  
  
  hits_df <-
    
    read.xlsx(
      hits_xlsx
    )
  
  
  
  hits_df$Antisense_RNA_5to3 <-
    
    as.character(
      hits_df$Antisense_RNA_5to3
    )
  
  
  
  hits_df$Gene_subseq <-
    
    as.character(
      hits_df$Gene_subseq
    )
  
  
  
  if(
    "deltaG" %in%
    colnames(hits_df)
  ){
    
    hits_df <-
      
      hits_df %>%
      
      select(
        -deltaG
      )
    
  }
  
  
  
  hits_df <-
    
    hits_df %>%
    
    left_join(
      
      mapping_df,
      
      by=c(
        
        "Antisense_RNA_5to3",
        
        "Gene_subseq"
        
      )
      
    )
  
  
  
  write.xlsx(
    
    hits_df,
    
    hits_xlsx,
    
    overwrite=TRUE
    
  )
  
  
  
  cat(
    "deltaG inserted\n"
  )
  
}