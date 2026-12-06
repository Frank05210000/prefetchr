# Make AI coding assistants aware of prefetchr. They were trained before this package
# existed, so they will not use it unless told: install a Claude Code skill (loaded
# automatically when a task matches its description) and add a short block to a
# project's CLAUDE.md / AGENTS.md (read by Claude Code, Codex, Cursor, Gemini CLI, ...).

.ai_begin <- "<!-- prefetchr:begin (managed by prefetchr::pf_ai_setup) -->"
.ai_end <- "<!-- prefetchr:end -->"

# Replace the managed block in a file, or append it; returns what was done.
.ai_upsert <- function(file, block) {
  new <- c(.ai_begin, block, .ai_end)
  old <- if (file.exists(file)) readLines(file, warn = FALSE) else character()
  b <- match(.ai_begin, old); e <- match(.ai_end, old)
  if (!is.na(b) && !is.na(e) && e > b) {
    out <- c(old[seq_len(b - 1L)], new, old[-seq_len(e)])
    what <- if (identical(out, old)) "unchanged" else "updated"
  } else {
    out <- c(old, if (length(old) && nzchar(old[length(old)])) "", new)
    what <- if (length(old)) "appended" else "created"
  }
  if (what != "unchanged") writeLines(out, file)
  what
}

.ai_remove <- function(file) {
  if (!file.exists(file)) return("absent")
  old <- readLines(file, warn = FALSE)
  b <- match(.ai_begin, old); e <- match(.ai_end, old)
  if (is.na(b) || is.na(e)) return("absent")
  out <- old[-(b:e)]
  while (length(out) && !nzchar(out[length(out)])) out <- out[-length(out)]
  if (!length(out)) { unlink(file); return("deleted") }
  writeLines(out, file); "removed"
}

#' Tell AI coding assistants that prefetchr exists.
pf_ai_setup <- function(project = NULL, skill = TRUE, files = c("CLAUDE.md", "AGENTS.md"),
                        skills_dir = file.path(Sys.getenv("HOME"), ".claude", "skills"),
                        remove = FALSE, quiet = FALSE) {
  src <- system.file("ai", package = "prefetchr")
  if (!nzchar(src)) stop("prefetchr's ai/ files are missing; reinstall the package")
  res <- character()
  if (skill) {
    dest <- file.path(skills_dir, "prefetchr")
    if (remove) {
      res["skill"] <- if (dir.exists(dest)) { unlink(dest, recursive = TRUE); "removed" } else "absent"
    } else {
      dir.create(dest, recursive = TRUE, showWarnings = FALSE)
      f <- file.path(dest, "SKILL.md")
      txt <- readLines(file.path(src, "skills", "prefetchr", "SKILL.md"), warn = FALSE)
      txt <- sub("^# prefetchr: (.*)$", paste0("# prefetchr ", utils::packageVersion("prefetchr"), ": \\1"), txt)
      res["skill"] <- if (file.exists(f) && identical(readLines(f, warn = FALSE), txt)) "unchanged"
                      else { writeLines(txt, f); if (file.exists(f)) "installed" else "failed" }
    }
    names(res)[length(res)] <- dest
  }
  if (!is.null(project)) {
    if (!dir.exists(project)) stop("project folder does not exist: ", project)
    block <- readLines(file.path(src, "project-block.md"), warn = FALSE)
    for (fn in files) {
      p <- file.path(normalizePath(project), fn)
      res[p] <- if (remove) .ai_remove(p) else .ai_upsert(p, block)
    }
  }
  if (!quiet) for (i in seq_along(res)) cat(sprintf("[pf_ai_setup] %-10s %s\n", res[[i]], names(res)[i]))
  invisible(res)
}

.onAttach <- function(libname, pkgname) {
  if (interactive() && !file.exists(file.path(Sys.getenv("HOME"), ".claude", "skills", "prefetchr", "SKILL.md")))
    packageStartupMessage("prefetchr: run pf_ai_setup() so AI coding assistants know to use this package.")
}
