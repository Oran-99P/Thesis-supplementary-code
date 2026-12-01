#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  
  library(openxlsx)
  library(dplyr)
  
})

# =========================================================
# BASE FOLDER
# =========================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_dir <- normalizePath(file.path(script_dir, ".."))
base_folder <- file.path(analysis_dir, "results")


run_folders <- c(
  
  "regions_12_31_and_58_82",
  
  "regions_12_31_and_36_82"
  
)


# =========================================================
# LOOP
# =========================================================

for(run in run_folders){
  
  cat(
    "\nProcessing:",
    run,
    "\n"
  )
  
  
  folder <-
    
    file.path(
      base_folder,
      run
    )
  
  
  
  hits_file <-
    
    file.path(
      
      folder,
      
      paste0(
        
        "snoGRUMPY_",
        
        run,
        
        "_9of9_windows_hits.xlsx"
        
      )
      
    )
  
  
  
  output_file <-
    
    file.path(
      
      folder,
      
      paste0(
        
        "snoGRUMPY_",
        
        run,
        
        "_9of9_windows_separated_sheets_hits.xlsx"
        
      )
      
    )
  
  
  
  hits_df <-
    
    read.xlsx(
      hits_file
    )
  
  
  
  # =========================================================
  # CREATE Region_type
  # =========================================================
  
  if(
    !"Region_type" %in%
    colnames(hits_df)
  ){
    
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
    
  }
  
  
  
  # =========================================================
  # WORKBOOK
  # =========================================================
  
  wb <- createWorkbook()
  
  
  
  # =========================================================
  # SUMMARY
  # =========================================================
  
  summary_list <- list()
  
  
  for(
    
    w in unique(
      hits_df$
      Antisense_window_start_end
    )
    
  ){
    
    
    sub_df <-
      
      hits_df[
        
        hits_df$
          Antisense_window_start_end==w,
        
      ]
    
    
    antisense_seq <-
      
      unique(
        
        sub_df$
          Antisense_RNA_5to3
        
      )[1]
    
    
    
    summary_list[[
      
      length(summary_list)+1
      
    ]] <-
      
      data.frame(
        
        Window=w,
        
        Antisense_RNA_5to3=
          antisense_seq,
        
        
        Total_hits=
          nrow(sub_df),
        
        
        Unique_genes=
          
          length(
            
            unique(
              
              sub_df$gene
              
            )
            
          ),
        
        
        Hits_in_3UTR=
          
          sum(
            sub_df$
              Region_type=="3UTR"
          ),
        
        
        Hits_in_5UTR=
          
          sum(
            sub_df$
              Region_type=="5UTR"
          ),
        
        
        Hits_in_CDS=
          
          sum(
            sub_df$
              Region_type=="CDS"
          )
        
      )
    
  }
  
  
  
  summary_df <-
    
    bind_rows(
      summary_list
    )
  
  
  
  summary_df <-
    
    summary_df %>%
    
    arrange(
      desc(Total_hits)
    )
  
  
  
  addWorksheet(
    wb,
    "SUMMARY"
  )
  
  
  
  writeData(
    wb,
    "SUMMARY",
    summary_df
  )
  
  
  
  # =========================================================
  # SHEET PER WINDOW
  # =========================================================
  
  all_windows <-
    
    sort(
      
      unique(
        
        hits_df$
          Antisense_window_start_end
        
      )
      
    )
  
  
  
  for(i in seq_along(all_windows)){
    
    w <- all_windows[i]
    
    
    sub_df <-
      
      hits_df[
        
        hits_df$
          Antisense_window_start_end==w,
        
      ]
    
    
    
    sheet_name <-
      
      gsub(
        "-",
        "_",
        w
      )
    
    
    sheet_name <-
      
      paste0(
        "W_",
        sheet_name
      )
    
    
    sheet_name <-
      
      substr(
        sheet_name,
        1,
        31
      )
    
    
    
    if(
      sheet_name %in%
      names(wb)
    ){
      
      sheet_name <-
        
        paste0(
          substr(sheet_name,1,25),
          "_",
          i
        )
      
    }
    
    
    
    addWorksheet(
      
      wb,
      
      sheet_name
      
    )
    
    
    
    writeData(
      
      wb,
      
      sheet_name,
      
      sub_df
      
    )
    
  }
  
  
  
  # =========================================================
  # SAVE
  # =========================================================
  
  saveWorkbook(
    
    wb,
    
    output_file,
    
    overwrite=TRUE
    
  )
  
  
  
  cat(
    "DONE\n"
  )
  
  cat(
    output_file,
    "\n"
  )
  
}