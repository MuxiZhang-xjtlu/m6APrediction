#' Encode DNA strings into positional nucleotide features
#'
#' This function takes a vector of DNA strings (e.g., 5-mers) and converts them
#' into a data frame where each column represents the nucleotide at each position.
#'
#' @param dna_strings A character vector of DNA sequences (all of equal length).
#'
#' @return A data frame where each column corresponds to a position in the input
#'         DNA sequences, encoded as factor levels A/T/C/G.
#'
#' @examples
#' dna_encoding(c("ATCGA", "TTCGA"))
#'
#' @export
dna_encoding <- function(dna_strings) {
  nn <- nchar(dna_strings[1])
  seq_m <- matrix(unlist(strsplit(dna_strings, "")),
                  ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' Predict m6A methylation status for multiple sequences
#'
#' This function takes a fitted machine learning model and a feature data frame,
#' applies DNA encoding, performs prediction, and returns m6A probabilities and status.
#'
#' @param ml_fit A fitted randomForest model object.
#' @param feature_df A data frame containing m6A input features including DNA_5mer.
#' @param positive_threshold Threshold (0–1) above which probability is called "Positive".
#'
#' @return A data frame that includes predicted m6A probability and predicted status.
#'
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' df <- read.csv(system.file("extdata", "m6A_input_example.csv",
#'                             package = "m6APrediction"))
#' prediction_multiple(model, df)
#' @import randomForest
#' @importFrom stats predict
#' @export
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length",
                  "distance_to_junction", "evolutionary_conservation", "DNA_5mer")
                %in% colnames(feature_df)))

  feature_df$RNA_type <- factor(feature_df$RNA_type,
                                levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))


  feature_df_t <- cbind(feature_df, dna_encoding(feature_df$DNA_5mer))

  predicted_m6A_prob_t <- predict(ml_fit, feature_df_t, type = "prob")
  predicted_m6A_prob <- predicted_m6A_prob_t[, "Positive"]

  predicted_m6A_status_t <- ifelse(predicted_m6A_prob > positive_threshold,
                                   "Positive", "Negative")
  predicted_m6A_status <- factor(predicted_m6A_status_t,
                                 levels = c("Negative", "Positive"))

  feature_df <- cbind(feature_df, predicted_m6A_prob, predicted_m6A_status)
  return(feature_df)
}

#' Predict m6A site status for a single sequence
#'
#' Wrapper function that takes individual feature values and runs prediction
#' using \code{prediction_multiple()}.
#'
#' @param ml_fit A fitted randomForest model object.
#' @param gc_content Numeric GC content.
#' @param RNA_type Character RNA type.
#' @param RNA_region Character region label.
#' @param exon_length Exon length (numeric).
#' @param distance_to_junction Distance to junction (numeric).
#' @param evolutionary_conservation Conservation score (numeric).
#' @param DNA_5mer A 5-mer DNA sequence.
#' @param positive_threshold Probability threshold for calling a site "Positive".
#'
#' @return A named vector containing predicted probability and predicted status.
#'
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' prediction_single(model,
#'                   gc_content = 0.55,
#'                   RNA_type = "mRNA",
#'                   RNA_region = "CDS",
#'                   exon_length = 150,
#'                   distance_to_junction = 25,
#'                   evolutionary_conservation = 0.8,
#'                   DNA_5mer = "ATCGA")
#'
#' @export
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region,
                              exon_length, distance_to_junction,
                              evolutionary_conservation, DNA_5mer,
                              positive_threshold = 0.5){
  single_df <- data.frame(
    gc_content = gc_content,
    RNA_type = RNA_type,
    RNA_region = RNA_region,
    exon_length = exon_length,
    distance_to_junction = distance_to_junction,
    evolutionary_conservation = evolutionary_conservation,
    DNA_5mer = DNA_5mer,
    stringsAsFactors = FALSE
  )

  single_df$RNA_type <- factor(single_df$RNA_type,
                               levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  single_df$RNA_region <- factor(single_df$RNA_region,
                                 levels = c("CDS", "intron", "3'UTR", "5'UTR"))

  pred_result <- prediction_multiple(ml_fit, single_df, positive_threshold)

  returned_vector <- c(
    predicted_m6A_prob   = pred_result$predicted_m6A_prob,
    predicted_m6A_status = as.character(pred_result$predicted_m6A_status)
  )

  return(returned_vector)
}

