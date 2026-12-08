############################
# OBTAINING COMPARISON COLUMN
############################

# FIX ME: comprobar que el nombre de las comparaciones se puede cambiar,

# This column must contain "comp" on the name 
comparison_col <- grep("comp", names(spectronaut_raw), ignore.case = TRUE, value = TRUE)

if (length(comparison_col) == 0) {
  stop("The comparison column could not be identified. Its name must contain ",
       "'comp' (case-insensitive). Columns found in the file: ",
       paste(names(spectronaut_raw), collapse = ", "), call. = FALSE)
}

if (length(comparison_col) > 1) {
  stop("The comparison column could not be identified: several columns contain ",
       "'comp' in their name: ", paste(comparison_col, collapse = ", "),
       call. = FALSE)
}
