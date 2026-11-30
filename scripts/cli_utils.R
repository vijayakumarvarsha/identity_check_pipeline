# Shared CLI parsing, path resolution, and TSV I/O helpers for the
# identity_check_pipeline R scripts. Zero external CLI-parser dependencies.

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    raw_path <- gsub("~+~", " ", sub("^--file=", "", file_arg[1L]), fixed = TRUE)
    return(normalizePath(raw_path, mustWork = FALSE))
  }
  NULL
}

get_script_dir <- function() {
  p <- get_script_path()
  if (is.null(p)) {
    return(normalizePath(getwd(), mustWork = FALSE))
  }
  dirname(p)
}

shell_quote <- function(tokens) {
  vapply(tokens, function(tok) {
    if (nzchar(tok) && grepl("^[A-Za-z0-9_@%+=:,./-]+$", tok)) {
      tok
    } else {
      paste0("'", gsub("'", "'\"'\"'", tok, fixed = TRUE), "'")
    }
  }, character(1L), USE.NAMES = FALSE) |> paste(collapse = " ")
}

.format_usage <- function(prog, description, spec, subcommands = NULL) {
  lines <- character()
  if (!is.null(description) && nzchar(description)) {
    lines <- c(lines, description, "")
  }
  if (!is.null(subcommands)) {
    lines <- c(lines, sprintf("Usage: Rscript %s <subcommand> [options]", prog), "", "Subcommands:")
    for (nm in names(subcommands)) {
      lines <- c(lines, sprintf("  %-12s %s", nm, subcommands[[nm]]$help %||% ""))
    }
    lines <- c(lines, "", "Run with `<subcommand> --help` for subcommand options.")
  } else {
    lines <- c(lines, sprintf("Usage: Rscript %s [options]", prog), "", "Options:")
    for (opt in spec) {
      flag_lbl <- if (identical(opt$type, "logical")) {
        opt$flag
      } else {
        sprintf("%s <%s>", opt$flag, opt$name)
      }
      meta <- character()
      if (isTRUE(opt$required)) meta <- c(meta, "required")
      if (!is.null(opt$choices)) meta <- c(meta, paste0("choices: ", paste(opt$choices, collapse = "|")))
      if (!is.null(opt$default) && !identical(opt$type, "logical")) {
        meta <- c(meta, paste0("default: ", opt$default))
      }
      suffix <- if (length(meta) > 0L) paste0(" [", paste(meta, collapse = "; "), "]") else ""
      lines <- c(lines, sprintf("  %-30s %s%s", flag_lbl, opt$help %||% "", suffix))
    }
    lines <- c(lines, sprintf("  %-30s %s", "-h, --help", "Show this help message and exit"))
  }
  paste(lines, collapse = "\n")
}

`%||%` <- function(x, y) if (is.null(x)) y else x

opt_def <- function(flag, name, type = "character", required = FALSE,
                    default = NULL, choices = NULL, help = "") {
  if (identical(type, "logical") && is.null(default)) default <- FALSE
  list(flag = flag, name = name, type = type, required = required,
       default = default, choices = choices, help = help)
}

parse_cli_args <- function(spec, description = "", prog = NULL,
                           args = commandArgs(trailingOnly = TRUE)) {
  if (is.null(prog)) {
    sp <- get_script_path()
    prog <- if (is.null(sp)) "script.R" else basename(sp)
  }

  if (any(args %in% c("-h", "--help"))) {
    cat(.format_usage(prog, description, spec), "\n")
    quit(save = "no", status = 0L)
  }

  by_flag <- setNames(spec, vapply(spec, `[[`, character(1L), "flag"))
  out <- setNames(lapply(spec, `[[`, "default"), vapply(spec, `[[`, character(1L), "name"))

  i <- 1L
  n <- length(args)
  while (i <= n) {
    tok <- args[i]
    if (!startsWith(tok, "--")) {
      stop(sprintf("Unexpected positional argument: %s (use --help for usage)", tok), call. = FALSE)
    }
    eq_pos <- regexpr("=", tok, fixed = TRUE)
    if (eq_pos > 0L) {
      flag <- substr(tok, 1L, eq_pos - 1L)
      inline_val <- substr(tok, eq_pos + 1L, nchar(tok))
      has_inline <- TRUE
    } else {
      flag <- tok
      inline_val <- NULL
      has_inline <- FALSE
    }

    opt <- by_flag[[flag]]
    if (is.null(opt)) {
      stop(sprintf("Unknown option: %s (use --help for usage)", flag), call. = FALSE)
    }

    if (identical(opt$type, "logical")) {
      if (has_inline) {
        out[[opt$name]] <- tolower(inline_val) %in% c("true", "t", "1", "yes")
      } else {
        out[[opt$name]] <- TRUE
      }
      i <- i + 1L
      next
    }

    if (has_inline) {
      raw_val <- inline_val
      i <- i + 1L
    } else {
      if (i + 1L > n) {
        stop(sprintf("Option %s requires a value", flag), call. = FALSE)
      }
      raw_val <- args[i + 1L]
      i <- i + 2L
    }

    val <- switch(opt$type,
      character = as.character(raw_val),
      numeric = {
        v <- suppressWarnings(as.numeric(raw_val))
        if (is.na(v)) stop(sprintf("Option %s expects a numeric value, got %s", flag, raw_val), call. = FALSE)
        v
      },
      integer = {
        v <- suppressWarnings(as.integer(raw_val))
        if (is.na(v) || as.character(v) != trimws(raw_val)) {
          stop(sprintf("Option %s expects an integer value, got %s", flag, raw_val), call. = FALSE)
        }
        v
      },
      stop(sprintf("Unsupported option type: %s", opt$type), call. = FALSE)
    )

    if (!is.null(opt$choices) && !(val %in% opt$choices)) {
      stop(sprintf("Invalid value %s for %s (must be one of: %s)",
                   val, flag, paste(opt$choices, collapse = ", ")), call. = FALSE)
    }
    out[[opt$name]] <- val
  }

  for (opt in spec) {
    if (isTRUE(opt$required) && is.null(out[[opt$name]])) {
      stop(sprintf("STOP: missing required option %s", opt$flag), call. = FALSE)
    }
  }
  out
}

parse_subcommand_cli <- function(subcommands, description = "", prog = NULL,
                                 args = commandArgs(trailingOnly = TRUE)) {
  if (is.null(prog)) {
    sp <- get_script_path()
    prog <- if (is.null(sp)) "script.R" else basename(sp)
  }
  if (length(args) == 0L || args[1L] %in% c("-h", "--help")) {
    cat(.format_usage(prog, description, NULL, subcommands = subcommands), "\n")
    quit(save = "no", status = if (length(args) == 0L) 2L else 0L)
  }
  cmd <- args[1L]
  if (!(cmd %in% names(subcommands))) {
    stop(sprintf("Unknown subcommand: %s (expected one of: %s)",
                 cmd, paste(names(subcommands), collapse = ", ")), call. = FALSE)
  }
  sub <- subcommands[[cmd]]
  parsed <- parse_cli_args(sub$spec, description = sub$help %||% "",
                           prog = paste(prog, cmd), args = args[-1L])
  parsed$cmd <- cmd
  parsed
}

# Load a headerless two-column TSV (`id<TAB>value`) into a named character vector.
# Empty values (`""`) become NA_character_. Preserves file row order.
load_id_map <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- sub("\r$", "", lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) {
    return(setNames(character(0L), character(0L)))
  }
  tab_pos <- regexpr("\t", lines, fixed = TRUE)
  if (any(tab_pos < 0L)) {
    bad <- which(tab_pos < 0L)[1L]
    stop(sprintf("Malformed line %d in %s: expected tab-separated key and value", bad, path), call. = FALSE)
  }
  keys <- substr(lines, 1L, tab_pos - 1L)
  vals <- substr(lines, tab_pos + 1L, nchar(lines))
  vals[vals == ""] <- NA_character_
  setNames(vals, keys)
}

msg <- function(...) {
  cat(sprintf(...), "\n", sep = "", file = stderr())
}
