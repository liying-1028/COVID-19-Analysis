# Load required packages
suppressPackageStartupMessages({
  library(RaMP)
  library(jsonlite)
})

# ---- Load annotated metabolite data ----
input_file <- "msi_annotated_meta_data.csv"
raw_output_file <- "msi_annotated_meta_data_with_RaMPdb.csv"
clean_output_file <- "msi_annotated_meta_data_with_RaMPdb_clean.csv"

if (!file.exists(input_file)) {
  stop(sprintf("Input file '%s' was not found.", input_file))
}

df <- read.csv(input_file, stringsAsFactors = FALSE, check.names = FALSE)

if (!"all_Isomers_IDs" %in% names(df)) {
  stop("Column 'all_Isomers_IDs' is required in the input file.")
}

if (!"RaMPdb" %in% names(df)) {
  df$RaMPdb <- NA_character_
}

# Create a RaMP database object once and reuse it for all queries
ramp_db <- RaMP::RaMP()

query_ramp_fast_cata <- function(analytes, db) {
  result <- tryCatch(
    {
      RaMP::rampFastCata(analytes = analytes, namesOrIds = "ids", db = db)
    },
    error = function(e) {
      message(sprintf("RaMP query failed for analytes %s: %s", paste(analytes, collapse = ", "), e$message))
      NULL
    }
  )

  if (is.null(result)) {
    return(NULL)
  }

  # Convert the result to JSON so it mirrors the structure saved from the API
  toJSON(result, dataframe = "rows", auto_unbox = TRUE, null = "null")
}

# Iterate over each row and query RaMP when annotations are available
for (idx in seq_len(nrow(df))) {
  iso_ids <- df$all_Isomers_IDs[[idx]]
  if (!is.na(iso_ids) && nzchar(iso_ids) && iso_ids != "No Annotation") {
    analytes <- trimws(strsplit(as.character(iso_ids), ";")[[1]])
    analytes <- analytes[analytes != ""]

    if (length(analytes) > 0) {
      json_result <- query_ramp_fast_cata(analytes, ramp_db)
      if (!is.null(json_result)) {
        df$RaMPdb[[idx]] <- json_result
      }
    }
  }
}

# Save raw RaMP responses
write.csv(df, raw_output_file, row.names = FALSE, na = "")

# ---- Clean and extract gene names ----

load_ramp_json <- function(value) {
  if (is.na(value) || value == "") {
    return(NULL)
  }
  parsed <- tryCatch(
    {
      fromJSON(value, simplifyVector = FALSE)
    },
    error = function(e) {
      message(sprintf("Failed to parse stored RaMP JSON: %s", e$message))
      NULL
    }
  )
  parsed
}

extract_gene_names <- function(ramp_result) {
  if (is.null(ramp_result) || length(ramp_result) == 0) {
    return(0)
  }

  gene_names <- character(0)

  for (component in ramp_result) {
    if (is.null(component)) {
      next
    }

    if (is.list(component) && !is.data.frame(component)) {
      # Handle nested lists converted from data frames
      component <- tryCatch(
        as.data.frame(component, stringsAsFactors = FALSE),
        error = function(e) NULL
      )
    }

    if (is.data.frame(component) && "rxn_partner_common_name" %in% names(component)) {
      partner_names <- component$rxn_partner_common_name
      partner_names <- partner_names[!is.na(partner_names)]
      if (length(partner_names)) {
        split_names <- unlist(strsplit(partner_names, ","))
        split_names <- trimws(split_names)
        gene_names <- c(gene_names, split_names[split_names != ""])
      }
    }
  }

  gene_names <- unique(gene_names)
  if (length(gene_names) == 0) {
    return(0)
  }

  paste(gene_names, collapse = "; ")
}

clean_df <- read.csv(raw_output_file, stringsAsFactors = FALSE, check.names = FALSE)

clean_df$RaMPdb <- vapply(clean_df$RaMPdb, function(x) {
  parsed <- load_ramp_json(x)
  extract_gene_names(parsed)
}, character(1), USE.NAMES = FALSE)

write.csv(clean_df, clean_output_file, row.names = FALSE, na = "")
