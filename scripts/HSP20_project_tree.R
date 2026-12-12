#!/usr/bin/env Rscript
# HSP15_project_tree.R
# Строит файловое дерево проекта (корень ищется выше по каталогам по 00_config.R / *.Rproj).
# БИОЛОГИЧЕСКИЙ СМЫСЛ: не анализ, а документация воспроизводимости - дерево показывает
# читателю, где лежат скрипты, данные, результаты и рукопись.
# Вход: файловая система проекта. Выход: консоль + docs/project_tree.txt + docs/project_tree.md
# Зависимости: только base R.

options(useFancyQuotes = FALSE)

cfg_tree <- list(
  max_depth  = 5,          # максимальная глубина вложенности
  max_items  = 60,         # максимум записей на каталог (остальные сворачиваются)
  show_size  = TRUE,       # показывать размеры файлов
  exclude    = c("^\\.git$", "^\\.Rproj\\.user$", "^\\.Rhistory$", "^\\.DS_Store$",
                 "^__pycache__$", "\\.RData$", "^renv/library$"),
  collapse   = c("data/gdc", "data/raw", "data/processed", "data/recount3",
                 "data/external", "data/clinical"),   # только счётчики, без перечисления
  write_files = TRUE
)

find_root <- function(start = getwd()) {
  d <- normalizePath(start, mustWork = TRUE)
  repeat {
    if (file.exists(file.path(d, "00_config.R")) ||
        length(list.files(d, pattern = "\\.Rproj$")) > 0) return(d)
    parent <- dirname(d)
    if (identical(parent, d)) stop("Корень проекта не найден: запустите внутри PanCancer-HSP.")
    d <- parent
  }
}

root <- find_root()
message("Корень проекта: ", root)

human <- function(b) {
  if (is.na(b)) return("")
  u <- c("B", "KB", "MB", "GB", "TB")
  i <- if (b > 0) min(floor(log(b, 1024)) + 1, 5) else 1
  sprintf("%.1f %s", b / 1024^(i - 1), u[i])
}

is_excluded <- function(name, rel) {
  any(vapply(cfg_tree$exclude, function(p) grepl(p, name) || grepl(p, rel), logical(1)))
}

summarize_dir <- function(full) {
  f <- list.files(full, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  d <- list.dirs(full, recursive = TRUE, full.names = FALSE)
  sz <- if (length(f)) sum(file.info(file.path(full, f))$size, na.rm = TRUE) else 0
  sprintf("[свернуто: %d файлов, %d подкаталогов, %s]", length(f), max(length(d) - 1, 0), human(sz))
}

lines <- character(0)
add <- function(x) lines <<- c(lines, x)

walk <- function(dir, prefix, depth) {
  nm <- list.files(dir, all.files = TRUE, no.. = TRUE)
  if (!length(nm)) return(invisible())
  full <- file.path(dir, nm)
  rel  <- substring(full, nchar(root) + 2)
  keep <- !mapply(is_excluded, nm, rel)
  nm <- nm[keep]; full <- full[keep]; rel <- rel[keep]
  if (!length(nm)) return(invisible())
  
  info <- file.info(full)
  isd  <- info$isdir %in% TRUE
  ord  <- order(!isd, tolower(nm))                  # сначала каталоги, потом файлы
  nm <- nm[ord]; full <- full[ord]; rel <- rel[ord]; isd <- isd[ord]
  size <- info$size[ord]
  link <- Sys.readlink(full)
  
  n_all     <- length(nm)
  show_n    <- min(n_all, cfg_tree$max_items)
  truncated <- n_all > show_n
  
  for (i in seq_len(show_n)) {
    last <- (i == show_n) && !truncated
    conn <- if (last) "\u2514\u2500\u2500 " else "\u251c\u2500\u2500 "
    kid  <- paste0(prefix, if (last) "    " else "\u2502   ")
    
    if (nzchar(link[i])) {                          # символическая ссылка
      add(paste0(prefix, conn, nm[i], " -> ", link[i]))
    } else if (isd[i]) {
      if (rel[i] %in% cfg_tree$collapse) {
        add(paste0(prefix, conn, nm[i], "/  ", summarize_dir(full[i])))
      } else if (depth >= cfg_tree$max_depth) {
        add(paste0(prefix, conn, nm[i], "/  [...]"))
      } else {
        add(paste0(prefix, conn, nm[i], "/"))
        walk(full[i], kid, depth + 1)
      }
    } else {
      lab <- if (cfg_tree$show_size) sprintf("%s  (%s)", nm[i], human(size[i])) else nm[i]
      add(paste0(prefix, conn, lab))
    }
  }
  if (truncated) {
    add(paste0(prefix, "\u2514\u2500\u2500 ... (+", n_all - show_n, " more)"))
  }
  invisible()
}

add(paste0(basename(root), "/"))
walk(root, "", 1)

# --- Сводка ---
all_files <- list.files(root, recursive = TRUE, all.files = TRUE, no.. = TRUE)
pat <- paste(cfg_tree$exclude, collapse = "|")
all_files <- all_files[!grepl(pat, all_files)]
ext <- tolower(tools::file_ext(all_files)); ext[ext == ""] <- "(none)"
ext_tab <- sort(table(ext), decreasing = TRUE)
top <- sub("/.*", "", all_files); top[!grepl("/", all_files)] <- "(root)"
top_tab <- sort(table(top), decreasing = TRUE)

summary_lines <- c(
  "",
  paste0("Files (after exclusions): ", length(all_files)),
  "By top-level folder:",
  paste0("  ", names(top_tab), ": ", as.integer(top_tab)),
  "Top extensions:",
  paste0("  ", names(head(ext_tab, 15)), ": ", as.integer(head(ext_tab, 15)))
)

header <- c(
  paste0("# File tree of ", basename(root)),
  paste0("# Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M")),
  ""
)

out <- c(header, lines, summary_lines)
cat(out, sep = "\n")

if (isTRUE(cfg_tree$write_files)) {
  docs <- file.path(root, "docs")
  if (!dir.exists(docs)) dir.create(docs, recursive = TRUE)
  p_txt <- file.path(docs, "project_tree.txt")
  p_md  <- file.path(docs, "project_tree.md")
  con <- file(p_txt, "w", encoding = "UTF-8"); writeLines(out, con); close(con)
  con <- file(p_md,  "w", encoding = "UTF-8")
  writeLines(c("# Project file tree", "", "```text", out, "```"), con); close(con)
  message("Сохранено: ", p_txt, " и ", p_md)
}