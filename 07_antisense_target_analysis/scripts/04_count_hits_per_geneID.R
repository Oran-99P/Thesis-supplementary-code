#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  
  library(openxlsx)
  library(dplyr)
  
})


# =========================================================
# BASE
# =========================================================

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1) stop("Run this script with Rscript.")
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
analysis_dir <- normalizePath(file.path(script_dir, ".."))
base_folder <- file.path(analysis_dir, "results")


runs <- c(
  
  "regions_12_31_and_58_82",
  
  "regions_12_31_and_36_82"
  
)



# =========================================================
# LOOP
# =========================================================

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
  
  
  
  hits_file <-
    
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
      hits_file
    )
  
  
  
  # =========================================================
  # SUMMARY
  # =========================================================
  
  gene_summary <-
    
    hits_df %>%
    
    group_by(
      
      gene
      
    ) %>%
    
    summarise(
      
      Annotation=
        
        first(
          Annotation
        ),
      
      Total_hits=n(),
      
      Total_windows=
        
        n_distinct(
          
          Antisense_window_start_end
          
        ),
      
      Windows=
        
        paste(
          
          sort(
            
            unique(
              
              Antisense_window_start_end
              
            )
            
          ),
          
          collapse=", "
          
        ),
      
      .groups="drop"
      
    ) %>%
    
    arrange(
      
      Total_hits
      
    )
  
  
  
  # =========================================================
  # TEXT
  # =========================================================
  
  txt <- c(
    
    "====================================================",
    
    "gene occurrence summary across snoGRUMPY windows",
    
    "====================================================",
    
    ""
    
  )
  
  
  
  for(i in 1:nrow(
    
    gene_summary
    
  )){
    
    
    gene_name <-
      
      gene_summary$
      gene[i]
    
    annotation <-
      
      gene_summary$
      Annotation[i]
    
    
    sub_df <-
      
      hits_df[
        
        hits_df$
          gene==gene_name,
        
      ]
    
    
    
    txt <- c(
      
      txt,
      
      paste0(
        "Gene: ",
        gene_name
      ),
      
      paste0(
        "Annotation: ",
        annotation
      ),
      
      paste0(
        "Total hits in workbook: ",
        nrow(sub_df)
      ),
      
      paste0(
        "Appears in ",
        n_distinct(
          sub_df$
            Antisense_window_start_end
        ),
        " windows"
      ),
      
      ""
      
    )
    
    
    
    per_window <-
      
      sub_df %>%
      
      group_by(
        
        Antisense_window_start_end
        
      ) %>%
      
      summarise(
        
        Hits=n(),
        
        
        Regions=
          
          paste(
            
            Region_type,
            
            collapse=", "
            
          )
        
      )
    
    
    
    for(j in 1:nrow(
      
      per_window
      
    )){
      
      
      txt <- c(
        
        txt,
        
        
        paste0(
          
          " Window ",
          
          
          per_window$
            Antisense_window_start_end[j],
          
          
          " : ",
          
          
          per_window$
            Hits[j],
          
          
          " hits (",
          
          
          per_window$
            Regions[j],
          
          
          ")"
          
        )
        
      )
      
    }
    
    
    
    txt <- c(
      
      txt,
      
      "",
      
      "----------------------------------------------------",
      
      ""
      
    )
    
  }
  
  
  
  # =========================================================
  # SAVE
  # =========================================================
  
  outfile <-
    
    file.path(
      
      folder,
      
      "gene_window_occurrence_summary.txt"
      
    )
  
  
  
  writeLines(
    
    txt,
    
    outfile
    
  )
  
  
  
  cat(
    
    "DONE\n"
    
  )
  
  
  
  cat(
    
    outfile,
    
    "\n"
    
  )
  
  # =========================================================
  # ADDITIONAL UTR-ONLY SUMMARY
  # =========================================================
  
  hits_df_utr <-
    
    hits_df %>%
    
    filter(
      
      Region_type %in%
        
        c(
          "3UTR",
          "5UTR"
        )
      
    )
  
  
  gene_summary_utr <-
    
    hits_df_utr %>%
    
    group_by(
      
      gene
      
    ) %>%
    
    summarise(
      
      Annotation=
        
        first(
          Annotation
        ),
      
      Total_hits=n(),
      
      Total_windows=
        
        n_distinct(
          Antisense_window_start_end
        ),
      
      Windows=
        
        paste(
          
          sort(
            
            unique(
              Antisense_window_start_end
            )
            
          ),
          
          collapse=", "
          
        ),
      
      .groups="drop"
      
    ) %>%
    
    arrange(
      
      Total_hits
      
    )
  
  
  
  txt_utr <- c(
    
    "====================================================",
    
    "gene occurrence summary across snoGRUMPY windows",
    
    "UTR HITS ONLY",
    
    "====================================================",
    
    ""
    
  )
  
  
  
  for(i in 1:nrow(
    gene_summary_utr
  )){
    
    
    gene_name <-
      
      gene_summary_utr$
      gene[i]
    
    
    annotation <-
      
      gene_summary_utr$
      Annotation[i]
    
    
    
    sub_df <-
      
      hits_df_utr[
        
        hits_df_utr$
          gene==gene_name,
        
      ]
    
    
    
    txt_utr <- c(
      
      txt_utr,
      
      paste0(
        "Gene: ",
        gene_name
      ),
      
      paste0(
        "Annotation: ",
        annotation
      ),
      
      paste0(
        "Total hits in workbook: ",
        nrow(sub_df)
      ),
      
      paste0(
        "Appears in ",
        n_distinct(
          sub_df$
            Antisense_window_start_end
        ),
        " windows"
      ),
      
      ""
      
    )
    
    
    
    per_window <-
      
      sub_df %>%
      
      group_by(
        
        Antisense_window_start_end
        
      ) %>%
      
      summarise(
        
        Hits=n(),
        
        Regions=
          
          paste(
            
            unique(
              Region_type
            ),
            
            collapse=", "
            
          ),
        
        .groups="drop"
        
      )
    
    
    
    for(j in 1:nrow(
      per_window
    )){
      
      
      txt_utr <- c(
        
        txt_utr,
        
        paste0(
          
          " Window ",
          
          per_window$
            Antisense_window_start_end[j],
          
          " : ",
          
          per_window$
            Hits[j],
          
          " hits (",
          
          per_window$
            Regions[j],
          
          ")"
          
        )
        
      )
      
    }
    
    
    
    txt_utr <- c(
      
      txt_utr,
      
      "",
      
      "----------------------------------------------------",
      
      ""
      
    )
    
  }
  
  
  
  outfile_utr <-
    
    file.path(
      
      folder,
      
      "gene_window_occurrence_summary_UTR_HITS_ONLY.txt"
      
    )
  
  
  
  writeLines(
    
    txt_utr,
    
    outfile_utr
    
  )
  
  
  
  cat(
    "UTR summary written\n"
  )
  
  cat(
    outfile_utr,
    "\n"
  )
  
}