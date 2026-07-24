#!/usr/bin/env Rscript
source(file.path("scripts", "lib", "common.R"))

suppressPackageStartupMessages(library(jsonlite))

shortlist <- fread(tab_path("Step8_conditional_A_feasibility_shortlist.tsv"))
source_file <- file.path(project_root, "config", "candidate_feasibility_sources_frozen.tsv")
feasibility <- fread(source_file)
stopifnot(setequal(shortlist$symbol, feasibility$mouse_symbol))

orthologue_cache <- proc_path("Step8_Ensembl_mouse_rat_candidate_orthologues.rds")
if (file.exists(orthologue_cache)) {
  orthologues <- readRDS(orthologue_cache)
} else {
  message("Querying Ensembl REST for mouse-to-rat candidate orthologues")
  orthologues <- rbindlist(lapply(shortlist$symbol, function(gene) {
    homology_url <- paste0(
      "https://rest.ensembl.org/homology/symbol/mus_musculus/", gene,
      "?target_species=rattus_norvegicus;type=orthologues;format=condensed;content-type=application/json"
    )
    ans <- tryCatch(jsonlite::fromJSON(homology_url, simplifyDataFrame = TRUE),
                    error = function(e) NULL)
    if (is.null(ans) || !length(ans$data$homologies) || !nrow(ans$data$homologies[[1]])) {
      return(data.table(
        mouse_symbol = gene, mouse_ensembl_id = NA_character_,
        rat_ensembl_id = NA_character_, rat_symbol = NA_character_,
        orthology_type = "No orthologue returned", ensembl_rest_url = homology_url
      ))
    }
    h <- as.data.table(ans$data$homologies[[1]])
    h <- h[species == "rattus_norvegicus"]
    if (!nrow(h)) {
      return(data.table(
        mouse_symbol = gene, mouse_ensembl_id = ans$data$id[1],
        rat_ensembl_id = NA_character_, rat_symbol = NA_character_,
        orthology_type = "No rat orthologue returned", ensembl_rest_url = homology_url
      ))
    }
    rbindlist(lapply(seq_len(nrow(h)), function(i) {
      rat_id <- h$id[i]
      lookup_url <- paste0("https://rest.ensembl.org/lookup/id/", rat_id,
                           "?content-type=application/json")
      lookup <- tryCatch(jsonlite::fromJSON(lookup_url), error = function(e) NULL)
      data.table(
        mouse_symbol = gene,
        mouse_ensembl_id = ans$data$id[1],
        rat_ensembl_id = rat_id,
        rat_symbol = if (is.null(lookup$display_name)) NA_character_ else lookup$display_name,
        orthology_type = h$type[i],
        ensembl_rest_url = homology_url
      )
    }))
  }), fill = TRUE)
  saveRDS(orthologues, orthologue_cache, compress = "xz")
}
orthologues[, rat_one_to_one := orthology_type == "ortholog_one2one" &
              !is.na(rat_symbol) & nzchar(rat_symbol)]
write_tsv(orthologues, "Step8_mouse_rat_candidate_orthologues_Ensembl_detailed.tsv")
orthologue_gene <- orthologues[, .(
  mouse_ensembl_id = paste(sort(unique(na.omit(mouse_ensembl_id))), collapse = ";"),
  rat_ensembl_id = paste(sort(unique(na.omit(rat_ensembl_id))), collapse = ";"),
  rat_symbol = paste(sort(unique(na.omit(rat_symbol))), collapse = ";"),
  orthology_type = paste(sort(unique(orthology_type)), collapse = ";"),
  ensembl_rest_url = ensembl_rest_url[1],
  rat_one_to_one = any(rat_one_to_one)
), by = .(mouse_symbol)]
write_tsv(orthologue_gene, "Step8_mouse_rat_candidate_orthologues_Ensembl.tsv")

selection <- merge(shortlist, orthologue_gene, by.x = "symbol", by.y = "mouse_symbol", all.x = TRUE)
selection <- merge(selection, feasibility, by.x = "symbol", by.y = "mouse_symbol", all.x = TRUE)
selection[, experimental_feasibility_pass :=
            rat_one_to_one & full_rat_protein_feasibility & nzchar(intervention_option)]
selection[, strict_final_A := strict_computational_A & experimental_feasibility_pass]
selection[, conditional_final_A := conditional_computational_A & experimental_feasibility_pass]
selection[, final_grade := fcase(
  strict_final_A, "A-strict",
  conditional_final_A, "A-conditional (GSE109315 is nominal trend)",
  conditional_computational_A & !experimental_feasibility_pass,
  "B-priority (computationally conditional-A; rat protein reagent limitation)",
  default = "B"
)]
selection[, qPCR_priority := conditional_final_A]
selection[, WB_priority := conditional_final_A]
selection[, IF_priority := conditional_final_A]
setorder(selection, -strict_final_A, -conditional_final_A, -evidence_score, meta_FDR)
write_tsv(selection, "Step8_final_candidate_grading_and_feasibility.tsv")
write_tsv(selection[conditional_final_A == TRUE], "Step8_final_conditional_A_candidates.tsv")
write_tsv(selection[conditional_final_A == FALSE], "Step8_feasibility_limited_priority_B_candidates.tsv")

summary <- data.table(
  metric = c(
    "strict_A_candidates", "conditional_A_before_feasibility",
    "conditional_A_after_feasibility", "protein_reagent_limited_priority_B"
  ),
  n = c(
    sum(selection$strict_final_A), nrow(shortlist),
    sum(selection$conditional_final_A), sum(!selection$experimental_feasibility_pass)
  ),
  interpretation = c(
    "No candidate had strict BH-FDR stress-susceptibility support",
    "Stress evidence is explicitly nominal-trend only",
    "Priority genes for minimal rat qPCR/WB/IF pre-validation",
    "Retained as secondary candidates; not discarded from the evidence matrix"
  )
)
write_tsv(summary, "Step8_final_candidate_grading_summary.tsv")

write_session_snapshot("Step8_candidate_feasibility_sessionInfo.txt")
message("Final feasibility grading complete. Strict A: ", sum(selection$strict_final_A),
        "; conditional A after feasibility: ", sum(selection$conditional_final_A))
