#' Extract metadata and summary statistics from a UK Biobank field page
#'
#' Uses a headless Chromium browser via \pkg{chromote} to render JavaScript content
#' from a UK Biobank field page and parse its title, description, type, units,
#' summary statistics, and category coding. Also extracts Minimum and Maximum.
#'
#' @param field_id UK Biobank field ID (e.g., 30710).
#' @param base_url Base URL for UKB Crystal fields.
#' @param wait Seconds to wait for JS to run (default = 2).
#' @param timeout Maximum seconds to wait for tables to appear (default = 10).
#' @param return_html If TRUE, returns the raw HTML for debugging.
#' @return List with elements: field_id, title, description, field_type, units,
#' coding_id, summary (named numeric vector), categories (if available).
#' @importFrom chromote ChromoteSession
#' @importFrom rvest read_html html_element html_elements html_text html_table html_attr
#' @importFrom stats setNames
#' @importFrom dplyr %>%
#' @export
extract_ukb_field <- function(field_id,
                              base_url = "https://biobank.ndph.ox.ac.uk/crystal/field.cgi?id=",
                              wait = 2,
                              timeout = 10,
                              return_html = FALSE) {

  if (!requireNamespace("chromote", quietly = TRUE))
    stop("Package 'chromote' is required. Install with install.packages('chromote').")

  url <- paste0(base_url, field_id)
  b <- chromote::ChromoteSession$new()
  on.exit(b$close(), add = TRUE)

  b$Page$navigate(url)
  Sys.sleep(wait)

  # Wait until tables render
  start <- Sys.time()
  while (TRUE) {
    n_tab <- tryCatch(b$Runtime$evaluate("document.querySelectorAll('table').length")$result$value,
                      error = function(e) 0)
    if (n_tab > 0 || (Sys.time() - start > timeout)) break
    Sys.sleep(0.25)
  }

  html <- b$Runtime$evaluate("document.documentElement.outerHTML")$result$value
  if (return_html) return(html)

  # remove <noscript> warning block
  html <- sub("(?s)<noscript>.*?</noscript>", "", html, perl = TRUE)
  page <- rvest::read_html(html)

  ## ---- Title / Description ----
  title <- page %>% html_element("h2") %>% html_text(trim = TRUE)
  desc  <- page %>% html_element("p") %>% html_text(trim = TRUE)

  tables <- page %>% html_elements("table")
  if (length(tables) == 0) stop("No tables found on field page.")

  # ---- Field properties ----
  prop_tab <- tables[grepl("Field properties", rvest::html_attr(tables, "summary"), ignore.case = TRUE)]
  if (length(prop_tab) == 0 && length(tables) >= 2) prop_tab <- list(tables[[2]])

  field_type <- units <- coding_id <- NA_character_
  n_total <- NA_real_

  if (length(prop_tab) > 0) {
    df <- prop_tab[[1]] %>% rvest::html_table(header = FALSE, fill = TRUE)
    ncol_df <- ncol(df)
    pairs <- seq(1, ncol_df, by = 3)
    kv <- lapply(pairs, function(i) {
      if (i + 1 <= ncol_df) data.frame(Key = df[[i]], Value = df[[i + 1]], stringsAsFactors = FALSE)
    })
    kv <- do.call(rbind, kv)
    kv <- kv[!is.na(kv$Key) & kv$Key != "", ]
    kv$Key <- trimws(kv$Key)
    kv$Value <- trimws(kv$Value)

    get_val <- function(key) {
      v <- kv$Value[match(key, kv$Key)]
      if (length(v) == 0 || is.na(v)) NA_character_ else v
    }

    field_type <- get_val("Value Type")
    if (!is.na(field_type) && grepl(",", field_type)) {
      parts <- trimws(strsplit(field_type, ",")[[1]])
      if (length(parts) > 1) {
        units <- parts[2]
        field_type <- parts[1]
      }
    }
	
	# find coding ID from HTML i.e., the digits that immediately follow string "encoded using Data-Coding "
    if (stringr::str_detect(page |> rvest::html_text(trim = TRUE), "encoded using Data-Coding"))  {
		coding_id <- page |> rvest::html_text(trim = TRUE) |>
			stringr::str_extract(pattern="(?s)(?<=encoded using Data-Coding )\\d+")
	}
	
    n_total   <- as.numeric(gsub("[^0-9]", "", get_val("Item count")))
  }

  # ---- Statistics ----
  summary_stats <- NULL
  stat_tables <- tables[grepl("Statistics", rvest::html_attr(tables, "summary"), ignore.case = TRUE)]
  if (length(stat_tables) > 0) {
    st <- stat_tables[[1]] %>% rvest::html_table()
    summary_stats <- setNames(suppressWarnings(as.numeric(st[[2]])), st[[1]])
  }

  # Extract numeric summaries (Mean, SD, etc.)
  li_texts <- page %>% html_elements("li") %>% html_text(trim = TRUE)
  mean_vals <- as.numeric(sub(".*Mean = ([0-9.]+).*", "\\1", li_texts[grepl("Mean", li_texts)]))
  sd_vals   <- as.numeric(sub(".*Std\\.dev = ([0-9.]+).*", "\\1", li_texts[grepl("Std\\.dev", li_texts)]))
  graph_max <- as.numeric(sub(".*graph maximum of ([0-9.]+).*", "\\1", li_texts[grepl("graph maximum", li_texts)]))
  n_above   <- as.numeric(sub("([0-9]+).*above graph maximum.*", "\\1", li_texts[grepl("above graph maximum", li_texts)]))

  if (length(mean_vals) > 0) summary_stats <- c(summary_stats, Mean = mean(mean_vals, na.rm = TRUE))
  if (length(sd_vals) > 0)   summary_stats <- c(summary_stats, SD = mean(sd_vals, na.rm = TRUE))

  # ---- Minimum / Maximum ----
  if (!is.null(summary_stats)) {
    if (!is.na(summary_stats["Minimum"]) || !is.na(summary_stats["Maximum"])) {
      summary_stats <- c(summary_stats,
                         MinVal = as.numeric(summary_stats["Minimum"]),
                         MaxVal = as.numeric(summary_stats["Maximum"]))
    }
  }

  # ---- Tail info ----
  if (!is.na(n_total) && length(graph_max) > 0 && length(n_above) > 0) {
    p_above <- mean(n_above, na.rm = TRUE) / n_total
    q_above <- 1 - p_above
    max_val <- summary_stats["Maximum"]
    extreme_q <- mean(graph_max, na.rm = TRUE) + 0.5 * (max_val - mean(graph_max, na.rm = TRUE))
    summary_stats <- c(summary_stats,
                       GraphMax = mean(graph_max, na.rm = TRUE),
                       N_total = n_total,
                       P_above = p_above,
                       Q_above = q_above,
                       ExtremeQuantile = extreme_q)
  }

  # ---- Categories ----
  categories <- NULL
  if (!is.na(coding_id)) {
    code_url <- paste0("https://biobank.ndph.ox.ac.uk/crystal/coding.cgi?id=", coding_id)
    b$Page$navigate(code_url)
    Sys.sleep(1)
    html2 <- b$Runtime$evaluate("document.documentElement.outerHTML")$result$value
    html2 <- sub("(?s)<noscript>.*?</noscript>", "", html2, perl = TRUE)
    cat_tab <- rvest::read_html(html2) %>% rvest::html_elements("table") %>% .[[2]] %>% rvest::html_table()
    names(cat_tab) <- c("Code", "Meaning")
    categories <- cat_tab
  }

  list(
    field_id = field_id,
    title = title,
    description = desc,
    field_type = field_type,
    units = units,
    coding_id = coding_id,
    summary = summary_stats,
    categories = categories
  )
}


#' Simulate a categorical UK Biobank variable
#'
#' Generates synthetic categorical data using a table of codes and meanings from a UKB coding page.
#'
#' @param codes_df Data frame with columns \code{Code} and \code{Meaning}.
#' @param N Number of samples to simulate.
#' @param probs Optional numeric vector of probabilities corresponding to \code{Code}.
#'
#' @return A data frame with columns:
#' \describe{
#'   \item{code}{Sampled code values.}
#'   \item{meaning}{Category labels corresponding to each code.}
#' }
#' @importFrom stats setNames
#' @export
#' @examples
#' codes <- data.frame(Code = 1:3, Meaning = c("A", "B", "C"))
#' simulate_categorical(codes, N = 10)
simulate_categorical <- function(codes_df, N = 10000, probs = NULL) {
  if (!is.data.frame(codes_df) || !all(c("Code","Meaning") %in% names(codes_df))) {
    stop("codes_df must have columns: Code, Meaning")
  }
  K <- nrow(codes_df)
  if (is.null(probs)) probs <- rep(1/K, K)
  probs <- probs / sum(probs)
  codes <- sample(codes_df$Code, N, replace = TRUE, prob = probs)
  meaning <- codes_df$Meaning[match(codes, codes_df$Code)]
  data.frame(code = codes, meaning = meaning, stringsAsFactors = FALSE)
}



#' Simulate a UK Biobank phenotype from its field page
#'
#' Downloads the field metadata and automatically generates synthetic data.
#' Continuous and integer fields are simulated using parametric or mixture distributions;
#' categorical fields are simulated using observed category codes.
#'
#' @param field_id Numeric or character. The UKB field ID (e.g., 30710).
#' @param N Number of samples to simulate.
#' @return A list containing:
#' \describe{
#'   \item{type}{Variable type ("numeric", "integer", or "categorical").}
#'   \item{data}{Simulated data vector or data frame.}
#'   \item{meta}{Extracted field metadata.}
#'   \item{generator}{Model fit details if numeric/integer.}
#' }
#' @export
simulate_ukb_field <- function(field_id, N = 10000) {
  info <- extract_ukb_field(field_id)

  message(sprintf("Field %s: %s (%s)", info$field_id, info$title, info$field_type))

  ## -------- numeric / integer ----------
  if (grepl("Integer|Continuous|Numeric", info$field_type, ignore.case = TRUE)) {
    if (is.null(info$summary))
      stop("No summary statistics found for numeric field.")

    s <- info$summary
    mean_ <- as.numeric(s["Mean"])
    sd_   <- as.numeric(s["SD"])

    ## extract quantiles
    q_names <- names(s)
    q_vals  <- suppressWarnings(as.numeric(s))
    quant_idx <- grepl("Decile|centile|quartile|Median", q_names, ignore.case = TRUE)
    quantiles <- numeric(0)
    if (any(quant_idx)) {
      for (i in seq_along(q_names[quant_idx])) {
        nm <- q_names[quant_idx][i]
        val <- q_vals[quant_idx][i]
        p <- if (grepl("Decile 1", nm, ignore.case = TRUE)) 0.1 else
             if (grepl("Decile 2", nm, ignore.case = TRUE)) 0.2 else
             if (grepl("Decile 3", nm, ignore.case = TRUE)) 0.3 else
             if (grepl("Decile 4", nm, ignore.case = TRUE)) 0.4 else
             if (grepl("Median", nm, ignore.case = TRUE)) 0.5 else
             if (grepl("Decile 6", nm, ignore.case = TRUE)) 0.6 else
             if (grepl("Decile 7", nm, ignore.case = TRUE)) 0.7 else
             if (grepl("Decile 8", nm, ignore.case = TRUE)) 0.8 else
             if (grepl("Decile 9", nm, ignore.case = TRUE)) 0.9 else
             NA_real_
        if (!is.na(p)) quantiles <- c(quantiles, setNames(val, sprintf("%.2f", p)))
      }
    }

    ## tail info
    tail_threshold <- as.numeric(s["GraphMax"])
    tail_prop      <- as.numeric(s["P_above"])

    ## choose numeric vs count generator
    if (grepl("Integer", info$field_type, ignore.case = TRUE)) {
      synth <- count_make_synth_auto(
        N = N,
        mean_target = mean_,
        sd_target   = sd_,
        quantiles   = quantiles
      )
      vtype <- "integer"
    } else {
      synth <- make_synth_auto(
        N = N,
        mean_target = mean_,
        sd_target   = sd_,
        quantiles   = quantiles,
        tail_threshold = tail_threshold,
        tail_prop = tail_prop
      )
      vtype <- "numeric"
    }

    return(list(
      type = vtype,
      data = synth$x,
      meta = info,
      generator = synth
    ))
  }

  ## -------- categorical ----------
  else if (stringr::str_detect(tmp$field_type, stringr::fixed("Categorical (single)")) &&
           !is.null(info$categories)) {
    cat_df <- info$categories
    probs <- rep(1 / nrow(cat_df), nrow(cat_df))
    simcat <- sample(cat_df$Meaning, size = N, replace = TRUE, prob = probs)
    return(list(
      type = "categorical",
      data = simcat,
      meta = info
    ))
  }

  ## -------- unknown ----------
  else {
    warning("Unknown or unsupported field type: ", info$field_type)
    return(info)
  }
}
#' Spike-and-slab (zero-inflated) fitter for continuous data — robust starts
#' Families: Normal (closed-form), Lognormal (optim), Gamma (optim)
#' Zero grid: c(0,0.02,0.04,0.06,0.08,0.10,0.15,0.20,0.30,0.40)
#' Loss = quantile MSE + tail MSE + mean MSE + sd MSE + zero-barrier
#'
#' @export
make_synth_auto <- function(
  N,
  mean_target,
  sd_target,
  quantiles = NULL,
  tail_threshold = NULL,
  tail_prop = NULL,
  min_val = NULL,
  max_val = NULL,
  seed = NULL
){
  if (!is.null(seed)) set.seed(seed)

  clamp_vals <- function(x){
    if (!is.null(min_val) && is.finite(min_val)) x <- pmax(x, min_val)
    if (!is.null(max_val) && is.finite(max_val)) x <- pmin(x, max_val)
    x
  }
  rel2 <- function(err, scale) (err / pmax(1e-8, abs(scale)))^2

  # mixture moments from spike-slab
  mix_moments <- function(pi0, mean_pos, var_pos){
    m <- (1 - pi0) * mean_pos
    s2 <- (1 - pi0) * (var_pos + mean_pos^2) - m^2
    list(mean = m, var = pmax(s2, 0))
  }

  mix_tail <- function(pi0, F_pos, t){
    if (is.null(t) || !is.finite(t)) return(NA_real_)
    if (t <= 0) return(1 - pi0)
    1 - (pi0 + (1 - pi0) * F_pos(t))
  }

  loss_components <- function(q_pred, q_tgt, tail_pred, tail_tgt, mean_pred, sd_pred, mean_t, sd_t){
    wq <- 1.0; wt <- 0.5; wm <- 1.0; ws <- 1.0
    Lq <- if (length(q_pred) && length(q_tgt)) sum(rel2(q_pred - q_tgt, q_tgt), na.rm = TRUE) else 0
    Lt <- if (is.finite(tail_pred) && is.finite(tail_tgt)) rel2(tail_pred - tail_tgt, tail_tgt) else 0
    Lm <- rel2(mean_pred - mean_t, mean_t)
    Ls <- rel2(sd_pred   - sd_t,   sd_t)
    wq*Lq + wt*Lt + wm*Lm + ws*Ls
  }

  zero_barrier <- function(pi0, p_vec, q_tgt){
    eps <- 1e-12
    if (!length(p_vec) || !any(q_tgt > eps)) return(0)
    p_min_pos <- min(p_vec[q_tgt > eps])
    if (pi0 <= p_min_pos) return(0)
    1e6 * (pi0 - p_min_pos)^2
  }

  # targets
  p_vec <- if (!is.null(quantiles) && length(quantiles)) as.numeric(names(quantiles)) else numeric(0)
  q_tgt <- if (length(p_vec)) as.numeric(quantiles) else numeric(0)

  # grid of zero masses
  zi_grid <- c(0,0.02,0.04,0.06,0.08,0.10,0.15,0.20,0.30,0.40)

  # ---------- family definitions ----------
  # Normal slab: CLOSED-FORM (no optimizer) — match overall mean/sd exactly
  normal_family <- list(
    fit = function(pi0){
      m_pos <- mean_target / pmax(1e-8, 1 - pi0)
      S2    <- sd_target^2 + mean_target^2
      v_pos <- S2 / pmax(1e-8, 1 - pi0) - m_pos^2
      v_pos <- pmax(v_pos, 1e-8)
      par <- c(mean = m_pos, sd = sqrt(v_pos))
      list(par = par)
    },
    q = function(par, p) qnorm(p, par["mean"], par["sd"]),
    F = function(par, x) pnorm(x, par["mean"], par["sd"]),
    r = function(par, n) rnorm(n, par["mean"], par["sd"])
  )

  # Lognormal slab: robust param map; optim with multi-start
  lnorm_family <- list(
    fit = function(pi0){
      # moment-matched start from overall → positive
      m_pos <- mean_target / pmax(1e-8, 1 - pi0)
      S2    <- sd_target^2 + mean_target^2
      E2p   <- S2 / pmax(1e-8, 1 - pi0)
      s2 <- log(pmax(E2p / pmax(m_pos^2, 1e-12), 1 + 1e-8))
      mu0 <- log(pmax(m_pos, 1e-12)) - 0.5 * s2
      par0 <- c(mu0, log(sqrt(s2)))
      # multi-start around par0
      starts <- rbind(
        par0,
        sweep(matrix(rnorm(2*3,0,0.25), ncol=2), 2, par0, `+`)
      )
      best <- list(val = Inf, par = par0)
      for(i in 1:nrow(starts)){
        par_init <- starts[i,]
        opt <- tryCatch(
          optim(par_init, function(par){
            mu <- par[1]; sg <- pmax(exp(par[2]), 1e-6)
            q_pred <- if (length(p_vec))
              sapply(p_vec, function(p) if (p <= pi0) 0 else qlnorm((p - pi0)/(1 - pi0), mu, sg)) else numeric(0)
            # mixture moments
            m_pos_hat <- exp(mu + 0.5*sg^2)
            v_pos_hat <- (exp(sg^2)-1)*exp(2*mu + sg^2)
            mm <- mix_moments(pi0, m_pos_hat, v_pos_hat)
            mean_pred <- mm$mean; sd_pred <- sqrt(mm$var)
            tail_pred <- if (!is.null(tail_threshold) && is.finite(tail_threshold))
              mix_tail(pi0, function(x) plnorm(x, mu, sg), tail_threshold) else NA_real_
            L <- loss_components(q_pred, q_tgt, tail_pred, tail_prop, mean_pred, sd_pred, mean_target, sd_target)
            L <- L + zero_barrier(pi0, p_vec, q_tgt)
            if (!is.finite(L)) 1e12 else L
          }, method="BFGS", control=list(maxit=600, reltol=1e-8)),
          error = function(e) NULL
        )
        if (!is.null(opt) && is.finite(opt$value) && opt$value < best$val) best <- list(val=opt$value, par=opt$par)
      }
      list(par = best$par)
    },
    q = function(par, p) { mu <- par[1]; sg <- pmax(exp(par[2]), 1e-6); qlnorm(p, mu, sg) },
    F = function(par, x) { mu <- par[1]; sg <- pmax(exp(par[2]), 1e-6); plnorm(x, mu, sg) },
    r = function(par, n) { mu <- par[1]; sg <- pmax(exp(par[2]), 1e-6); rlnorm(n, mu, sg) }
  )

  # Gamma slab: robust maps + multi-start
  gamma_family <- list(
    fit = function(pi0){
      m_pos <- mean_target / pmax(1e-8, 1 - pi0)
      S2    <- sd_target^2 + mean_target^2
      v_pos <- S2 / pmax(1e-8, 1 - pi0) - m_pos^2
      v_pos <- pmax(v_pos, 1e-8)
      k0 <- pmax(1e-3, m_pos^2 / v_pos)
      th0 <- pmax(1e-6, v_pos / m_pos)
      par0 <- c(log(k0), log(th0))
      starts <- rbind(
        par0,
        sweep(matrix(rnorm(2*3,0,0.25), ncol=2), 2, par0, `+`)
      )
      best <- list(val=Inf, par=par0)
      for(i in 1:nrow(starts)){
        par_init <- starts[i,]
        opt <- tryCatch(
          optim(par_init, function(par){
            k <- pmax(exp(par[1]), 1e-5)
            th <- pmin(1e6, pmax(exp(par[2]), 1e-8))
            q_pred <- if (length(p_vec))
              sapply(p_vec, function(p) if (p <= pi0) 0 else qgamma((p - pi0)/(1 - pi0), shape=k, scale=th)) else numeric(0)
            m_pos_hat <- k*th
            v_pos_hat <- k*th^2
            mm <- mix_moments(pi0, m_pos_hat, v_pos_hat)
            mean_pred <- mm$mean; sd_pred <- sqrt(mm$var)
            tail_pred <- if (!is.null(tail_threshold) && is.finite(tail_threshold))
              mix_tail(pi0, function(x) pgamma(x, shape=k, scale=th), tail_threshold) else NA_real_
            L <- loss_components(q_pred, q_tgt, tail_pred, tail_prop, mean_pred, sd_pred, mean_target, sd_target)
            L <- L + zero_barrier(pi0, p_vec, q_tgt)
            if (!is.finite(L)) 1e12 else L
          }, method="BFGS", control=list(maxit=600, reltol=1e-8)),
          error=function(e) NULL
        )
        if (!is.null(opt) && is.finite(opt$value) && opt$value < best$val) best <- list(val=opt$value, par=opt$par)
      }
      list(par = best$par)
    },
    q = function(par, p){ k <- pmax(exp(par[1]), 1e-5); th <- pmin(1e6, pmax(exp(par[2]), 1e-8)); qgamma(p, shape=k, scale=th) },
    F = function(par, x){ k <- pmax(exp(par[1]), 1e-5); th <- pmin(1e6, pmax(exp(par[2]), 1e-8)); pgamma(x, shape=k, scale=th) },
    r = function(par, n){ k <- pmax(exp(par[1]), 1e-5); th <- pmin(1e6, pmax(exp(par[2]), 1e-8)); rgamma(n, shape=k, scale=th) }
  )

  fams <- list(
    normal   = normal_family,
    lognormal= lnorm_family,
    gamma    = gamma_family
  )

  # ---------- evaluate all candidates ----------
  losses <- c(); params <- list(); samplers <- list()

  for (fam_name in names(fams)) {
    fam <- fams[[fam_name]]
    for (pi0 in zi_grid) {
      # fit slab (or closed-form for normal)
      fit <- fam$fit(pi0)
      par <- fit$par

      # predicted mixture quantiles
      q_pred <- if (length(p_vec))
        sapply(p_vec, function(p){
          if (p <= pi0) 0 else fam$q(par, (p - pi0)/(1 - pi0))
        }) else numeric(0)

      # mixture tail
      tail_pred <- if (!is.null(tail_threshold) && is.finite(tail_threshold))
        mix_tail(pi0, function(x) fam$F(par, x), tail_threshold) else NA_real_

      # mixture moments
      # compute slab moments per family
      if (fam_name == "normal") {
        m_pos_hat <- par["mean"]; v_pos_hat <- par["sd"]^2
      } else if (fam_name == "lognormal") {
        mu <- par[1]; sg <- pmax(exp(par[2]), 1e-6)
        m_pos_hat <- exp(mu + 0.5*sg^2)
        v_pos_hat <- (exp(sg^2)-1)*exp(2*mu + sg^2)
      } else { # gamma
        k <- pmax(exp(par[1]), 1e-5); th <- pmin(1e6, pmax(exp(par[2]), 1e-8))
        m_pos_hat <- k*th; v_pos_hat <- k*th^2
      }
      mm <- mix_moments(pi0, m_pos_hat, v_pos_hat)
      mean_pred <- mm$mean; sd_pred <- sqrt(mm$var)

      L <- loss_components(q_pred, q_tgt, tail_pred, tail_prop, mean_pred, sd_pred, mean_target, sd_target)
      L <- L + zero_barrier(pi0, p_vec, q_tgt)
      if (!is.finite(L)) L <- 1e12

      nm <- paste0(fam_name, "_pi", round(pi0*100))
      losses[nm] <- L
      params[[nm]] <- list(family = fam_name, pi0 = pi0, par = par)
      samplers[[nm]] <- local({
        fam_local <- fam; par_local <- par; pi0_local <- pi0
        function(n){
          z <- rbinom(n, 1, pi0_local)
          y <- fam_local$r(par_local, n)
          clamp_vals(ifelse(z == 1, 0, y))
        }
      })
    }
  }

  if (!length(losses) || all(!is.finite(losses))) stop("No valid spike-and-slab fit found.")

  winner <- names(which.min(losses))
  x <- samplers[[winner]](N)

  list(
    x = x,
    winner = winner,
    params = params[[winner]],
    losses = sort(losses),
    diagnostics = list(
      zi_grid = zi_grid,
      quantiles = quantiles,
      tail_threshold = tail_threshold,
      tail_prop = tail_prop,
      min_val = min_val,
      max_val = max_val
    )
  )
}


#' Automatically simulate count-like UKB variables (auto-discovering)
#'
#' Uses a Monte Carlo search over Poisson, NegBin, ZIP, and ZINB families
#' with optional floor/ceiling truncation and zero-inflation. Now includes
#' optional min/max clamping from UKB "Minimum" and "Maximum" fields.
#'
#' @param N Number of samples to generate.
#' @param mean_target Target mean.
#' @param sd_target Target sd.
#' @param quantiles Optional named numeric vector of target quantiles.
#' @param min_val Optional lower bound from UKB "Minimum".
#' @param max_val Optional upper bound from UKB "Maximum".
#' @param seed RNG seed.
#' @return list with elements:
#'   \item{x}{length-N integer vector of simulated counts}
#'   \item{winner}{best configuration}
#'   \item{params}{fitted parameters}
#'   \item{losses}{all candidate losses}
#'   \item{diagnostics}{inputs and metadata}
#' @importFrom stats rpois rnbinom rbinom qpois qnbinom quantile sd
#' @export
count_make_synth_auto <- function(
  N,
  mean_target,
  sd_target,
  quantiles = NULL,
  min_val = NULL,
  max_val = NULL,
  seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(is.numeric(mean_target), is.numeric(sd_target))
  if (mean_target <= 0 || sd_target <= 0)
    stop("mean_target and sd_target must be positive.")

  var_target <- sd_target^2
  p_vec <- if (!is.null(quantiles) && length(quantiles)) as.numeric(names(quantiles)) else numeric(0)
  q_tgt <- if (length(p_vec)) as.numeric(quantiles) else numeric(0)

  # helper for bounds
  apply_bounds <- function(x) {
    x <- as.integer(round(x))
    if (!is.null(min_val) && is.finite(min_val)) x <- pmax(x, as.integer(min_val))
    if (!is.null(max_val) && is.finite(max_val)) x <- pmin(x, as.integer(max_val))
    x
  }

  # candidate grid
  families     <- c("poisson", "negbin", "zip", "zinb")
  pi_grid      <- c(0, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5)
  floor_grid   <- c(0, 1, 2, 3)
  ceiling_grid <- c(NA, 5, 10, 20)
  M_eval       <- min(30000L, max(10000L, N))

  loss_from_sample <- function(samp) {
    samp <- apply_bounds(samp)
    m  <- mean(samp); sd_ <- stats::sd(samp)
    mean_loss <- ((m  - mean_target) / max(mean_target, 1e-8))^2
    sd_loss   <- ((sd_ - sd_target)   / max(sd_target,   1e-8))^2
    q_loss <- 0
    if (length(p_vec)) {
      q_emp <- as.numeric(stats::quantile(samp, probs = p_vec, names = FALSE, type = 8))
      q_loss <- sum(((q_emp - q_tgt) / pmax(1, abs(q_tgt)))^2)
    }
    mean_loss + sd_loss + q_loss
  }

  results <- list()

  # ---- Grid search ----
  for (fam in families) {
    for (pi0 in pi_grid) {
      for (fl in floor_grid) {
        for (ce in ceiling_grid) {
          samp <- switch(
            fam,
            "poisson" = rpois(M_eval, lambda = mean_target),
            "negbin"  = {
              k_nb <- mean_target^2 / max(1e-8, var_target - mean_target)
              if (!is.finite(k_nb) || k_nb <= 0) k_nb <- 1e8
              stats::rnbinom(M_eval, size = k_nb, mu = mean_target)
            },
            "zip" = {
              lambda_zip <- mean_target / max(1e-6, 1 - pi0)
              z <- stats::rbinom(M_eval, 1, pi0)
              y <- rpois(M_eval, lambda_zip)
              ifelse(z == 1, 0L, y)
            },
            "zinb" = {
              k_nb <- mean_target^2 / max(1e-8, var_target - mean_target)
              if (!is.finite(k_nb) || k_nb <= 0) k_nb <- 1e8
              mu_base <- mean_target / max(1e-6, 1 - pi0)
              z <- stats::rbinom(M_eval, 1, pi0)
              y <- stats::rnbinom(M_eval, size = k_nb, mu = mu_base)
              ifelse(z == 1, 0L, y)
            }
          )
          # enforce floor/ceiling + global min/max
          samp <- apply_bounds(pmax(pmin(samp, ce, na.rm = TRUE), fl))
          loss <- loss_from_sample(samp)

          results[[length(results) + 1]] <- data.frame(
            family = fam,
            pi = pi0,
            floor = fl,
            ceiling = ce,
            loss = loss
          )
        }
      }
    }
  }

  res_df <- do.call(rbind, results)
  best   <- res_df[which.min(res_df$loss), ]

  # ---- Final generation under best settings ----
  fam_best <- as.character(best$family)
  pi_best  <- best$pi
  fl_best  <- best$floor
  ce_best  <- best$ceiling

  gen_final <- switch(
    fam_best,
    "poisson" = function(n) rpois(n, lambda = mean_target),
    "negbin"  = function(n) {
      k_nb <- mean_target^2 / max(1e-8, var_target - mean_target)
      if (!is.finite(k_nb) || k_nb <= 0) k_nb <- 1e8
      stats::rnbinom(n, size = k_nb, mu = mean_target)
    },
    "zip" = function(n) {
      lambda_zip <- mean_target / max(1e-6, 1 - pi_best)
      z <- stats::rbinom(n, 1, pi_best)
      y <- rpois(n, lambda_zip)
      ifelse(z == 1, 0L, y)
    },
    "zinb" = function(n) {
      k_nb <- mean_target^2 / max(1e-8, var_target - mean_target)
      if (!is.finite(k_nb) || k_nb <= 0) k_nb <- 1e8
      mu_base <- mean_target / max(1e-6, 1 - pi_best)
      z <- stats::rbinom(n, 1, pi_best)
      y <- stats::rnbinom(n, size = k_nb, mu = mu_base)
      ifelse(z == 1, 0L, y)
    }
  )

  x_final <- gen_final(N)
  x_final <- apply_bounds(pmax(pmin(x_final, ce_best, na.rm = TRUE), fl_best))

  params <- list(
    family = fam_best,
    pi = pi_best,
    floor = fl_best,
    ceiling = ce_best
  )

  list(
    x = x_final,
    winner = best,
    params = params,
    losses = res_df[order(res_df$loss), ],
    diagnostics = list(
      mean_target = mean_target,
      sd_target = sd_target,
      quantiles = quantiles,
      min_val = min_val,
      max_val = max_val,
      M_eval = M_eval
    )
  )
}

#' UKB-style summary plot for a simulated field (enhanced min/max handling)
#'
#' Handles missing or extreme GraphMax gracefully; automatically determines
#' sensible lower and upper x-axis limits based on UKB field metadata and data.
#'
#' @param sim Output from \code{\link{simulate_ukb_field}}.
#' @param bins Number of histogram bins (default = 120).
#' @param color Fill color for bars.
#' @return ggplot2 object (invisibly).
#' @import ggplot2
#' @export
summarize_ukb_simulation_ukbstyle <- function(sim, bins = 120, color = "#275A68") {
  stopifnot(!is.null(sim$data))
  s <- sim$meta$summary
  x <- as.numeric(sim$data)
  x <- x[is.finite(x)]

  # ---- Core stats ----
  field_label <- sprintf("UKB Field %s: %s (%s)",
                         sim$meta$field_id, sim$meta$title, sim$meta$field_type)
  mean_true <- suppressWarnings(as.numeric(s["Mean"]))
  sd_true   <- suppressWarnings(as.numeric(s["SD"]))
  graph_max <- suppressWarnings(as.numeric(s["GraphMax"]))
  p_above   <- suppressWarnings(as.numeric(s["P_above"]))
  n_total   <- suppressWarnings(as.numeric(s["N_total"]))
  if (is.na(n_total)) n_total <- length(x)

  # ---- Determine sensible upper bound ----
  if (is.na(graph_max) || graph_max <= 0 || !is.finite(graph_max) || all(x <= 0)) {
    graph_max <- quantile(x, 0.99, na.rm = TRUE)
    warning(sprintf("GraphMax missing or invalid — using 99th percentile (%.2f).", graph_max))
  }
  if (all(x > graph_max, na.rm = TRUE)) {
    graph_max <- quantile(x, 0.995, na.rm = TRUE)
    warning("All simulated values exceed GraphMax; expanded to 99.5th percentile.")
  }

  # ---- Determine sensible lower bound ----
  min_val <- NA_real_
  if (!is.null(s["MinVal"])) min_val <- suppressWarnings(as.numeric(s["MinVal"]))
  if (is.na(min_val) && !is.null(s["Minimum"])) min_val <- suppressWarnings(as.numeric(s["Minimum"]))

  # if no UKB min, use data-driven fallback (0.1st percentile)
  if (is.na(min_val) || !is.finite(min_val)) {
    min_val <- quantile(x, 0.001, na.rm = TRUE)
    message(sprintf("No UKB minimum found — using 0.1%% empirical percentile (%.2f).", min_val))
  }

  # slightly expand lower limit for visual padding
  range_pad <- 0.02 * (graph_max - min_val)
  xmin <- min_val - range_pad
  xmin <- max(xmin, min(x, na.rm = TRUE) - range_pad)

  # ensure xlim is well-ordered
  if (xmin >= graph_max) xmin <- min(x, na.rm = TRUE)

  # ---- Trim out-of-range values for plotting ----
  x <- x[is.finite(x)]
  n_above <- sum(x > graph_max)
  p_above <- n_above / length(x)

  # ---- Quantile comparison ----
  q_names <- names(s)
  q_vals  <- suppressWarnings(as.numeric(s))
  quant_idx <- grepl("Decile|Median|Minimum|Maximum", q_names, ignore.case = TRUE)
  quant_true <- numeric(0)
  if (any(quant_idx)) {
    for (i in seq_along(q_names[quant_idx])) {
      nm <- q_names[quant_idx][i]
      val <- q_vals[quant_idx][i]
      p <- if (grepl("Decile 1", nm, ignore.case = TRUE)) 0.1 else
           if (grepl("Decile 2", nm, ignore.case = TRUE)) 0.2 else
           if (grepl("Decile 3", nm, ignore.case = TRUE)) 0.3 else
           if (grepl("Decile 4", nm, ignore.case = TRUE)) 0.4 else
           if (grepl("Median", nm, ignore.case = TRUE)) 0.5 else
           if (grepl("Decile 6", nm, ignore.case = TRUE)) 0.6 else
           if (grepl("Decile 7", nm, ignore.case = TRUE)) 0.7 else
           if (grepl("Decile 8", nm, ignore.case = TRUE)) 0.8 else
           if (grepl("Decile 9", nm, ignore.case = TRUE)) 0.9 else
           NA_real_
      if (!is.na(p)) quant_true <- c(quant_true, setNames(val, sprintf("%.2f", p)))
    }
  }
  if (length(quant_true)) {
    quant_sim <- vapply(as.numeric(names(quant_true)),
                        function(p) stats::quantile(x, p, na.rm = TRUE),
                        numeric(1))
    df_quant <- data.frame(
      Quantile = as.numeric(names(quant_true)),
      True = as.numeric(quant_true),
      Simulated = as.numeric(quant_sim)
    )
    cat("\n--- Quantile Comparison ---\n")
    print(df_quant, row.names = FALSE, digits = 3)
  }

  # ---- Summary messages ----
  cat("\nMean (true/sim):", sprintf("%.3f / %.3f", mean_true, mean(x, na.rm = TRUE)))
  cat("\nSD   (true/sim):", sprintf("%.3f / %.3f", sd_true, stats::sd(x, na.rm = TRUE)))
  cat(sprintf("\nRange shown: [%.2f, %.2f] | %.1f%% above GraphMax (≈ %.0f items)\n",
              xmin, graph_max, 100 * p_above, n_above))

  # ---- Plot ----
  df <- data.frame(x = x[x >= xmin & x <= graph_max])
  if (nrow(df) == 0) {
    warning("All simulated values outside range; plotting full data.")
    df <- data.frame(x = x)
  }

  bins <- max(20, min(bins, floor(sqrt(nrow(df)))))

  p <- ggplot(df, aes(x)) +
    geom_histogram(bins = bins, fill = color, color = "white", linewidth = 0.1) +
    theme_minimal(base_size = 13) +
    coord_cartesian(xlim = c(xmin, graph_max)) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.02))) +
    labs(
      title = field_label,
      subtitle = sprintf("Mean = %.2f   SD = %.2f   %.1f%% above %.2f (%.0f items)",
                         mean_true, sd_true, 100 * p_above, graph_max, n_above),
      x = paste0("Value (", ifelse(is.character(sim$meta$units),
                                   sim$meta$units, "count"), ")"),
      y = NULL
    ) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11),
      axis.title.x = element_text(size = 12),
      plot.background = element_rect(fill = "white", color = "white")
    )

  print(p)
  invisible(p)
}
