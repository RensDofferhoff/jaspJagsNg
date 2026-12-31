# JAGS model parsing, D11-safe column aliasing, user R-code evaluation, and formatting helpers.

`%||%` <- function(a, b) if (is.null(a)) b else a

.jags_is_empty_model <- function(model_text) {
  if (is.null(model_text) || length(model_text) == 0L || is.na(model_text[1L])) return(TRUE)
  compact <- gsub("\\s+", "", as.character(model_text)[1L])
  !nzchar(compact) || identical(compact, "model{}")
}

.jags_is_ident_char <- function(ch) {
  grepl("^[A-Za-z0-9._]$", ch, perl = TRUE)
}

.jags_strip_comments <- function(text) {
  if (is.null(text) || !nzchar(text)) return("")
  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  out <- character(n)
  k <- 0L
  in_str <- FALSE
  delim <- ""
  i <- 1L
  while (i <= n) {
    ch <- chars[i]
    if (!in_str) {
      if (ch == "\"" || ch == "'") {
        in_str <- TRUE
        delim <- ch
      } else if (ch == "#") {
        while (i <= n && chars[i] != "\n") i <- i + 1L
        next
      }
    } else if (ch == "\\" && i < n) {
      k <- k + 1L; out[k] <- ch; i <- i + 1L
      k <- k + 1L; out[k] <- chars[i]; i <- i + 1L
      next
    } else if (ch == delim) {
      in_str <- FALSE
      delim <- ""
    }
    k <- k + 1L
    out[k] <- ch
    i <- i + 1L
  }
  if (k == 0L) "" else paste0(out[seq_len(k)], collapse = "")
}

# Build lookup tables mapping every dataset alias (physical name, D11 token, display name)
# to its unique canonical physical column name (matching `view$to_data_frame()` columns 1:1).
.jags_dataset_col_lookup <- function(data) {
  if (is.null(data) || length(data$columns) == 0L) {
    return(list(
      tokens           = character(0),
      display_by_token = stats::setNames(character(0), character(0)),
      token_by_any     = stats::setNames(character(0), character(0)),
      aliases_by_token = list()
    ))
  }
  all_names <- unique(as.character(data$columns))
  resolve_phys <- function(nm) {
    if (!is.null(data$fingerprints) && is.function(data$fingerprints$resolve_physical)) {
      res <- tryCatch(data$fingerprints$resolve_physical(nm), error = function(e) nm)
      if (is.character(res) && length(res) == 1L && !is.na(res) && nzchar(res)) return(res)
    }
    nm
  }

  phys_for_all <- vapply(all_names, resolve_phys, character(1L), USE.NAMES = FALSE)
  phys_tokens <- unique(phys_for_all)

  disps <- vapply(phys_tokens, function(tk) {
    d <- tryCatch(data$display_name(tk), error = function(e) tk)
    if (is.null(d) || length(d) == 0L || is.na(d[1L])) tk else as.character(d)[1L]
  }, character(1L), USE.NAMES = FALSE)
  disp_by_tok <- stats::setNames(disps, phys_tokens)

  token_by_any <- stats::setNames(phys_for_all, all_names)
  for (i in seq_along(phys_tokens)) {
    if (nzchar(disps[i])) token_by_any[[disps[i]]] <- phys_tokens[i]
  }

  aliases_by_token <- stats::setNames(vector("list", length(phys_tokens)), phys_tokens)
  for (k in names(token_by_any)) {
    pt <- unname(token_by_any[[k]])
    aliases_by_token[[pt]] <- unique(c(aliases_by_token[[pt]], k))
  }

  list(
    tokens           = phys_tokens,
    display_by_token = disp_by_tok,
    token_by_any     = token_by_any,
    aliases_by_token = aliases_by_token
  )
}

# Scan `text` for free-token references to any key in `candidates` (longest-first),
# honoring string literals and `#` comments (while allowing candidate names containing `#`
# to match outside comments).
.jags_scan_free_tokens <- function(text, candidates, replacements = NULL) {
  if (is.null(text) || !nzchar(text) || length(candidates) == 0L) {
    return(list(found = character(0), text = text %||% ""))
  }
  cands <- unique(as.character(candidates))
  cands <- cands[!is.na(cands) & nzchar(cands)]
  if (length(cands) == 0L) return(list(found = character(0), text = text))

  cands <- cands[order(nchar(cands), decreasing = TRUE)]
  cand_chars <- lapply(cands, function(s) strsplit(s, "", fixed = TRUE)[[1L]])
  cand_lens <- lengths(cand_chars)

  chars <- strsplit(text, "", fixed = TRUE)[[1L]]
  n <- length(chars)
  do_replace <- !is.null(replacements)
  out_parts <- if (do_replace) character(n) else NULL
  out_k <- 0L
  found <- character(0)

  in_str <- FALSE
  delim <- ""
  i <- 1L
  while (i <= n) {
    ch <- chars[i]
    if (in_str) {
      if (do_replace) { out_k <- out_k + 1L; out_parts[out_k] <- ch }
      if (ch == "\\" && i < n) {
        i <- i + 1L
        if (do_replace) { out_k <- out_k + 1L; out_parts[out_k] <- chars[i] }
      } else if (ch == delim) {
        in_str <- FALSE
        delim <- ""
      }
      i <- i + 1L
      next
    }

    if (ch == "\"" || ch == "'") {
      in_str <- TRUE
      delim <- ch
      if (do_replace) { out_k <- out_k + 1L; out_parts[out_k] <- ch }
      i <- i + 1L
      next
    }

    left_ok <- (i == 1L) || !.jags_is_ident_char(chars[i - 1L])
    matched_idx <- 0L
    if (left_ok) {
      for (ci in seq_along(cands)) {
        end_i <- i + cand_lens[ci] - 1L
        if (end_i > n || chars[i] != cand_chars[[ci]][1L]) next
        if ((end_i == n || !.jags_is_ident_char(chars[end_i + 1L])) &&
            identical(chars[i:end_i], cand_chars[[ci]])) {
          matched_idx <- ci
          break
        }
      }
    }

    if (matched_idx > 0L) {
      tok_hit <- cands[matched_idx]
      if (!(tok_hit %in% found)) found <- c(found, tok_hit)
      if (do_replace) {
        out_k <- out_k + 1L
        out_parts[out_k] <- replacements[[tok_hit]] %||% tok_hit
      }
      i <- i + cand_lens[matched_idx]
      next
    }

    if (ch == "#") {
      while (i <= n && chars[i] != "\n") i <- i + 1L
      if (i <= n && chars[i] == "\n") {
        if (do_replace) { out_k <- out_k + 1L; out_parts[out_k] <- "\n" }
        i <- i + 1L
      }
      next
    }

    if (do_replace) { out_k <- out_k + 1L; out_parts[out_k] <- ch }
    i <- i + 1L
  }

  new_text <- if (!do_replace) text else if (out_k == 0L) "" else paste0(out_parts[seq_len(out_k)], collapse = "")
  list(found = found, text = new_text)
}

# Extract LHS parameter names from comment-stripped JAGS model text (mirroring BoundControlJAGSTextArea).
.jags_extract_lhs_parameters <- function(model_text, exclude_names = character(0)) {
  if (is.null(model_text) || !nzchar(model_text)) return(character(0))
  lines <- unlist(strsplit(.jags_strip_comments(model_text), "[;\n]", perl = TRUE), use.names = FALSE)
  params <- character(0)
  for (ln in lines) {
    if (!grepl("(<-|=|~)", ln, perl = TRUE)) next
    lhs <- trimws(sub("(<-|=|~).*$", "", ln, perl = TRUE))
    if (!nzchar(lhs)) next
    if (grepl("^[A-Za-z][A-Za-z0-9._]*\\s*\\(.*\\)$", lhs, perl = TRUE)) {
      lhs <- trimws(sub("^[^\\(]+\\((.*)\\)$", "\\1", lhs, perl = TRUE))
    }
    if (grepl("[", lhs, fixed = TRUE)) lhs <- trimws(sub("\\[.*$", "", lhs, perl = TRUE))
    if (nzchar(lhs) && !(lhs %in% exclude_names) && !(lhs %in% params) &&
        !(lhs %in% c("model", "data", "for", "in"))) {
      params <- c(params, lhs)
    }
  }
  params
}

# Parse `opts$model` (either JAGSTextArea object or raw character string).
.jags_parse_model_option <- function(raw_model, col_lookup) {
  clean_chr <- function(x) {
    if (is.null(x) || length(x) == 0L) return(character(0))
    v <- as.character(unlist(x, use.names = FALSE))
    v[!is.na(v) & nzchar(v)]
  }
  if (is.character(raw_model)) {
    m_txt <- paste(raw_model, collapse = "\n")
    m_orig <- m_txt
    decl_cols <- character(0)
    decl_params <- character(0)
  } else if (is.list(raw_model)) {
    m_txt <- as.character(raw_model[["model"]] %||% raw_model[["modelOriginal"]] %||% "")[1L]
    m_orig <- as.character(raw_model[["modelOriginal"]] %||% m_txt)[1L]
    decl_cols <- clean_chr(raw_model[["columns"]])
    decl_params <- clean_chr(raw_model[["parameters"]])
  } else {
    m_txt <- ""; m_orig <- ""; decl_cols <- character(0); decl_params <- character(0)
  }

  active_text <- if (!.jags_is_empty_model(m_txt)) m_txt else m_orig
  resolved_decl_cols <- unname(col_lookup$token_by_any[decl_cols])
  scan_res <- .jags_scan_free_tokens(active_text, names(col_lookup$token_by_any))
  scanned_cols <- if (length(scan_res$found) > 0L) unname(col_lookup$token_by_any[scan_res$found]) else character(0)
  model_cols <- unique(c(resolved_decl_cols, scanned_cols))
  model_cols <- model_cols[!is.na(model_cols) & nzchar(model_cols)]

  exclude_nms <- unique(c(model_cols, unname(col_lookup$display_by_token[model_cols])))
  params <- if (length(decl_params) > 0L) decl_params else .jags_extract_lhs_parameters(active_text, exclude_names = exclude_nms)

  list(
    model_text = active_text,
    model_orig = m_orig,
    model_cols = model_cols,
    parameters = params,
    is_empty   = .jags_is_empty_model(active_text)
  )
}

# Normalize `userData` or `initialValues` from QML `JagsTableView` (2-col list), data.frame,
# row-list, or named list into `list(names = chr, codes = chr)`.
.jags_parse_kv_table <- function(input) {
  empty <- list(names = character(0), codes = character(0))
  if (is.null(input) || length(input) == 0L) return(empty)

  filter_kv <- function(p_vals, c_vals) {
    n <- min(length(p_vals), length(c_vals))
    if (n == 0L) return(empty)
    p_vals <- trimws(p_vals[seq_len(n)])
    c_vals <- trimws(c_vals[seq_len(n)])
    keep <- !is.na(p_vals) & nzchar(p_vals) & !is.na(c_vals) & nzchar(c_vals) & c_vals != "..."
    list(names = p_vals[keep], codes = c_vals[keep])
  }

  # Case 1: Classic QML JagsTableView (2-column list with `$values`)
  if (is.list(input) && !is.data.frame(input) && is.null(names(input)) && length(input) >= 2L &&
      is.list(input[[1L]]) && !is.null(names(input[[1L]])) && ("values" %in% names(input[[1L]]))) {
    return(filter_kv(
      as.character(unlist(input[[1L]][["values"]], use.names = FALSE)),
      as.character(unlist(input[[2L]][["values"]], use.names = FALSE))
    ))
  }

  # Case 2: data.frame with >= 2 columns
  if (is.data.frame(input) && ncol(input) >= 2L && nrow(input) > 0L) {
    return(filter_kv(as.character(input[[1L]]), as.character(input[[2L]])))
  }

  # Case 3: Named list like list(k = "70", n = 100)
  if (is.list(input) && !is.null(names(input)) && all(nzchar(names(input)))) {
    c_vals <- vapply(input, function(v) {
      if (is.null(v) || length(v) == 0L) return("")
      if (is.character(v)) return(trimws(v[1L]))
      paste(deparse(v, width.cutoff = 500L), collapse = " ")
    }, character(1L), USE.NAMES = FALSE)
    return(filter_kv(names(input), c_vals))
  }

  # Case 4: Unnamed list of row dicts list(list(Parameter="k", `R Code`="70"), ...)
  if (is.list(input) && is.null(names(input))) {
    p_out <- vapply(input, function(row) {
      if (!is.list(row) || length(row) < 2L) return("")
      as.character(row[["Parameter"]] %||% row[["parameter"]] %||% row[[1L]] %||% "")[1L]
    }, character(1L), USE.NAMES = FALSE)
    c_out <- vapply(input, function(row) {
      if (!is.list(row) || length(row) < 2L) return("")
      as.character(row[["R Code"]] %||% row[["code"]] %||% row[["value"]] %||% row[[2L]] %||% "")[1L]
    }, character(1L), USE.NAMES = FALSE)
    return(filter_kv(p_out, c_out))
  }

  empty
}

# Locate dataset column tokens referenced inside userData / initialValues R code.
.jags_find_code_columns <- function(kv_list, col_lookup) {
  all_keys <- names(col_lookup$token_by_any)
  if (length(all_keys) == 0L) return(character(0))
  found_toks <- character(0)
  for (kv in kv_list) {
    for (code_str in (kv$codes %||% character(0))) {
      expr <- tryCatch(parse(text = code_str), error = function(e) NULL)
      if (!is.null(expr)) {
        hits <- intersect(unique(all.vars(expr)), all_keys)
        if (length(hits) > 0L) found_toks <- union(found_toks, unname(col_lookup$token_by_any[hits]))
      }
      sc <- .jags_scan_free_tokens(code_str, all_keys)
      if (length(sc$found) > 0L) found_toks <- union(found_toks, unname(col_lookup$token_by_any[sc$found]))
    }
  }
  unique(found_toks[!is.na(found_toks) & nzchar(found_toks)])
}

.jags_build_alias_repls <- function(alias_map, col_lookup) {
  repls <- list()
  if (is.null(alias_map) || length(alias_map$cols) == 0L || is.null(col_lookup)) return(repls)
  for (tok in alias_map$cols) {
    safe <- unname(alias_map$to_safe[[tok]])
    aliases <- col_lookup$aliases_by_token[[tok]] %||% c(tok, unname(col_lookup$display_by_token[[tok]]))
    for (al in unique(aliases)) {
      if (!is.null(al) && !is.na(al) && nzchar(al)) repls[[al]] <- safe
    }
  }
  repls
}

# Rewrite free references to dataset columns (physical name, D11 token, OR display name) in
# JAGS model text to JAGS-valid ASCII safe identifiers via `alias_map`.
.jags_rewrite_model_aliases <- function(model_text, alias_map, col_lookup) {
  repls <- .jags_build_alias_repls(alias_map, col_lookup)
  if (length(repls) == 0L) return(.jags_strip_comments(model_text))
  .jags_scan_free_tokens(model_text, names(repls), replacements = repls)$text
}

# Convert a dataset column cleanly for JAGS via `jaspNg::jasp_coerce_numeric()`:
# - Numeric/integer/logical/temporal or numeric-labeled factors -> double values
# - Non-numeric factors/strings (e.g. "High", "Low", "Mid") -> 1-indexed integers in canonical factor order
.jags_convert_column <- function(vec) {
  res <- jaspNg::jasp_coerce_numeric(
    vec, allow_ordinal_labels = TRUE, allow_na = TRUE, allow_inf = TRUE, error_mode = "list"
  )
  if (isTRUE(res$ok)) return(res$value)
  as.integer(jaspNg::jasp_to_factor(vec))
}

# Evaluate `userData` (chains = 1) or `initialValues` (per-chain) R code safely under sandbox guards.
.jags_eval_user_code <- function(kv, type = c("initial values", "data"), chains = 1L,
                                 dat_env_list = list(), alias_map = NULL, col_lookup = NULL) {
  type <- match.arg(type)
  if (is.null(kv) || length(kv$names) == 0L) return(list(ok = TRUE, value = NULL))

  eval_env <- list2env(dat_env_list, parent = globalenv())
  repls <- .jags_build_alias_repls(alias_map, col_lookup)
  n_runs <- if (type == "data") 1L else as.integer(chains)
  output <- vector("list", length = n_runs)

  for (j in seq_len(n_runs)) {
    one_out <- list()
    for (i in seq_along(kv$names)) {
      p_nm <- kv$names[i]
      code_s <- kv$codes[i]
      if (!nzchar(code_s) || identical(code_s, "...")) next

      parsed <- tryCatch(parse(text = code_s), error = function(e) e)
      if (inherits(parsed, "error") && length(repls) > 0L) {
        rewritten <- .jags_scan_free_tokens(code_s, names(repls), replacements = repls)$text
        parsed2 <- tryCatch(parse(text = rewritten), error = function(e) NULL)
        if (!is.null(parsed2)) parsed <- parsed2
      }
      if (inherits(parsed, "error")) {
        return(list(
          ok    = FALSE,
          error = sprintf("The R code for %s ('%s') could not be parsed:\n%s",
                          type, p_nm, conditionMessage(parsed))
        ))
      }

      val <- tryCatch(
        jaspNg::jasp_with_sandbox_guards(
          eval(parsed, envir = eval_env),
          single_core = TRUE, null_device = TRUE, quiet = TRUE
        ),
        error = function(e) e
      )
      if (inherits(val, "error")) {
        return(list(
          ok    = FALSE,
          error = sprintf("The R code for %s ('%s') failed with error:\n%s",
                          type, p_nm, conditionMessage(val))
        ))
      }
      if (!is.numeric(val) && !is.logical(val)) {
        return(list(
          ok    = FALSE,
          error = sprintf(
            "The result of %s R code for '%s' should be numeric, but got mode '%s' and class '%s'.",
            type, p_nm, mode(val), paste(class(val), collapse = ", ")
          )
        ))
      }
      one_out[[p_nm]] <- if (is.logical(val)) as.numeric(val) else val
    }
    output[[j]] <- one_out
  }

  if (type == "data") {
    res <- output[[1L]]
    return(list(ok = TRUE, value = if (length(res) == 0L) NULL else res))
  }
  list(ok = TRUE, value = if (all(lengths(output) == 0L)) NULL else output)
}

# Format JAGS compilation/runtime errors with pure-R bracket-balance diagnostics & alias/D11 decoding.
.jags_format_error <- function(err, model_text = "", alias_map = NULL, data = NULL) {
  raw_msg <- trimws(if (inherits(err, "condition")) conditionMessage(err) else as.character(err)[1L])
  if (!nzchar(raw_msg)) raw_msg <- "Unknown JAGS error."

  if (is.character(model_text) && nzchar(model_text)) {
    chars <- strsplit(.jags_strip_comments(model_text), "", fixed = TRUE)[[1L]]
    notes <- character(0)
    for (pr in list(c("[", "]"), c("{", "}"), c("(", ")"))) {
      c1 <- sum(chars == pr[1L])
      c2 <- sum(chars == pr[2L])
      if (c1 != c2) {
        notes <- c(notes, sprintf(
          "The model contains more '%s' than '%s' (%d vs %d).",
          if (c1 > c2) pr[1L] else pr[2L],
          if (c1 > c2) pr[2L] else pr[1L],
          max(c1, c2), min(c1, c2)
        ))
      }
    }
    if (length(notes) > 0L) raw_msg <- paste0(raw_msg, "\n\nIn addition:\n", paste(notes, collapse = "\n"))
  }

  if (!is.null(alias_map) && length(alias_map$cols) > 0L) {
    raw_msg <- jaspNg::jasp_decode_aliases(raw_msg, alias_map, data = data)
  }
  jaspNg::jasp_decode(raw_msg)
}

# Pure-R Unicode subscript formatter for indexed JAGS parameters (e.g. "mu[1]" -> "mu₁").
.jags_param_to_unicode <- function(x) {
  sub_digits <- c(
    "0" = "\u2080", "1" = "\u2081", "2" = "\u2082", "3" = "\u2083", "4" = "\u2084",
    "5" = "\u2085", "6" = "\u2086", "7" = "\u2087", "8" = "\u2088", "9" = "\u2089"
  )
  vapply(as.character(x), function(s) {
    if (is.na(s) || !grepl("[", s, fixed = TRUE)) return(s)
    reg <- regmatches(s, regexec("^([^\\[]+)\\[([^\\]]+)\\](.*)$", s, perl = TRUE))[[1L]]
    if (length(reg) < 4L) return(s)
    mapped <- vapply(strsplit(reg[3L], "", fixed = TRUE)[[1L]], function(ch) {
      if (ch == ",") "\u201a" else if (ch %in% names(sub_digits)) unname(sub_digits[[ch]]) else ch
    }, character(1L), USE.NAMES = FALSE)
    paste0(reg[2L], paste0(mapped, collapse = ""), reg[4L])
  }, character(1L), USE.NAMES = FALSE)
}

# Safe parser for parameter subset specifications like "1:4" or "1, 3, 5:8" (no arbitrary eval).
.jags_parse_subset <- function(subset_str, n_total) {
  if (n_total <= 0L) return(list(ok = TRUE, indices = integer(0)))
  s <- jaspNg::jasp_cell_str(subset_str, default = "")
  if (!nzchar(s)) return(list(ok = TRUE, indices = seq_len(n_total)))

  parts <- trimws(strsplit(s, ",", fixed = TRUE)[[1L]])
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) return(list(ok = TRUE, indices = seq_len(n_total)))

  out <- integer(0)
  for (pt in parts) {
    if (grepl("^[0-9]+$", pt, perl = TRUE)) {
      v <- suppressWarnings(as.integer(pt))
      if (is.na(v) || v < 1L || v > n_total) {
        return(list(ok = FALSE, error = sprintf("Parameter subset index '%s' is out of range (1..%d).", pt, n_total)))
      }
      out <- c(out, v)
    } else if (grepl("^[0-9]+\\s*:\\s*[0-9]+$", pt, perl = TRUE)) {
      bounds <- as.integer(trimws(strsplit(pt, ":", fixed = TRUE)[[1L]]))
      if (any(is.na(bounds)) || any(bounds < 1L) || any(bounds > n_total)) {
        return(list(ok = FALSE, error = sprintf("Parameter subset range '%s' is out of range (1..%d).", pt, n_total)))
      }
      out <- c(out, seq.int(bounds[1L], bounds[2L]))
    } else {
      return(list(
        ok    = FALSE,
        error = sprintf("Invalid parameter subset entry '%s'. Expected integers or ranges such as '1:4' or '1, 3, 5:8'.", pt)
      ))
    }
  }
  list(ok = TRUE, indices = out)
}
