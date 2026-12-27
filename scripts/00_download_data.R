#!/usr/bin/env Rscript
# Phase 1: Download AACR Project GENIE BPC CRC v2.0-public (syn39433168)
# Requires SYNAPSE_PAT set in .Renviron (excluded from git).
# Never logs or prints the Personal Access Token, and writes only to data/raw/.

suppressPackageStartupMessages({
  library(genieBPC)
  library(httr)
  library(jsonlite)
})

if (file.exists(".Renviron") && !nzchar(Sys.getenv("SYNAPSE_PAT"))) {
  readRenviron(".Renviron")
}

pat <- Sys.getenv("SYNAPSE_PAT")
if (!nzchar(pat)) {
  stop(
    "SYNAPSE_PAT is empty. Add `SYNAPSE_PAT=your_token_here` to `.Renviron` in the project root.",
    call. = FALSE
  )
}

raw_dir <- file.path("data", "raw")
crc_dir <- file.path(raw_dir, "CRC_v2.0")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

message("Authenticating with Synapse via genieBPC...")
genieBPC::set_synapse_credentials(pat = pat)

message("Pulling GENIE BPC CRC v2.0-public tables into ", crc_dir, "...")
genieBPC::pull_data_synapse(
  cohort = "CRC",
  version = "v2.0-public",
  download_location = raw_dir,
  pat = pat
)

# Also check parent release folder (syn39433168) and its subfolders for
# panel gene-coverage files (e.g., data_gene_panel_*.txt / genomic_information.txt)
# not listed in genieBPC::synapse_tables, so panel gene coverage can be verified
# explicitly rather than treating "not tested" as "wild type".
list_synapse_children <- function(parent_id, token) {
  url <- "https://repo-prod.prod.sagebase.org/repo/v1/entity/children"
  all_results <- list()
  next_token <- NULL
  repeat {
    body <- list(
      parentId = parent_id,
      includeTypes = list("file", "folder")
    )
    if (!is.null(next_token)) body$nextPageToken <- next_token
    res <- httr::POST(
      url = url,
      body = jsonlite::toJSON(body, auto_unbox = TRUE),
      httr::add_headers(Authorization = paste0("Bearer ", token)),
      httr::content_type_json()
    )
    if (httr::status_code(res) != 200) break
    parsed <- httr::content(res, "parsed", encoding = "UTF-8")
    if (length(parsed$page) > 0) {
      all_results <- c(all_results, parsed$page)
    }
    if (is.null(parsed$nextPageToken) || !nzchar(parsed$nextPageToken)) break
    next_token <- parsed$nextPageToken
  }
  all_results
}

download_synapse_entity <- function(entity_id, dest_dir, token) {
  bundle_url <- paste0("https://repo-prod.prod.sagebase.org/repo/v1/entity/", entity_id, "/bundle2")
  req_obj <- list(
    includeEntity = TRUE,
    includeFileHandles = TRUE,
    includeRestrictionInformation = TRUE
  )
  res <- httr::POST(
    url = bundle_url,
    body = jsonlite::toJSON(req_obj, auto_unbox = TRUE),
    httr::add_headers(Authorization = paste0("Bearer ", token)),
    httr::content_type_json()
  )
  if (httr::status_code(res) != 200) return(invisible(FALSE))
  bundle <- httr::content(res, "parsed", encoding = "UTF-8")
  if (isTRUE(bundle$restrictionInformation$hasUnmetAccessRequirement)) return(invisible(FALSE))
  if (length(bundle$fileHandles) == 0) return(invisible(FALSE))

  fh <- bundle$fileHandles[[1]]
  dest_path <- file.path(dest_dir, fh$fileName)
  if (file.exists(dest_path)) return(invisible(TRUE))

  batch_url <- "https://file-prod.prod.sagebase.org/file/v1/fileHandle/batch"
  batch_body <- list(
    includeFileHandles = TRUE,
    includePreSignedURLs = TRUE,
    requestedFiles = list(list(
      fileHandleId = fh$id,
      associateObjectId = entity_id,
      associateObjectType = "FileEntity"
    ))
  )
  res_batch <- httr::POST(
    url = batch_url,
    body = jsonlite::toJSON(batch_body, auto_unbox = TRUE),
    httr::add_headers(Authorization = paste0("Bearer ", token)),
    httr::content_type_json()
  )
  if (httr::status_code(res_batch) != 200) return(invisible(FALSE))
  parsed_batch <- httr::content(res_batch, "parsed", encoding = "UTF-8")
  pre_url <- parsed_batch$requestedFiles[[1]]$preSignedURL
  if (is.null(pre_url)) return(invisible(FALSE))

  httr::GET(pre_url, httr::write_disk(dest_path, overwrite = TRUE))
  message("Downloaded supplementary release file: ", fh$fileName)
  invisible(TRUE)
}

message("Checking syn39433168 release folder for supplementary panel/metadata files...")
top_children <- list_synapse_children("syn39433168", pat)
for (item in top_children) {
  if (grepl("FileEntity$", item$type)) {
    download_synapse_entity(item$id, crc_dir, pat)
  } else if (grepl("Folder$", item$type)) {
    sub_dir <- file.path(crc_dir, gsub("[^A-Za-z0-9._-]", "_", item$name))
    dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
    sub_children <- list_synapse_children(item$id, pat)
    for (sub_item in sub_children) {
      if (grepl("FileEntity$", sub_item$type)) {
        download_synapse_entity(sub_item$id, sub_dir, pat)
      }
    }
  }
}

downloaded <- list.files(crc_dir, recursive = TRUE, full.names = FALSE)
message("Download complete. Files present under ", crc_dir, " (", length(downloaded), "):")
for (f in sort(downloaded)) {
  message("  - ", f)
}
