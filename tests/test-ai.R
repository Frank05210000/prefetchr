library(prefetchr)
d <- tempfile(); dir.create(d); sk <- tempfile()
writeLines(c("# My project", "keep me"), file.path(d, "CLAUDE.md"))
r <- pf_ai_setup(project = d, skills_dir = sk, quiet = TRUE)
stopifnot(file.exists(file.path(sk, "prefetchr", "SKILL.md")),
          grepl("^---", readLines(file.path(sk, "prefetchr", "SKILL.md"))[1]))
cl <- readLines(file.path(d, "CLAUDE.md"))
stopifnot(cl[1] == "# My project", any(grepl("pf_gpu_lmfit", cl)), file.exists(file.path(d, "AGENTS.md")))
r2 <- pf_ai_setup(project = d, skills_dir = sk, quiet = TRUE)          # idempotent
stopifnot(all(r2 == "unchanged"), identical(readLines(file.path(d, "CLAUDE.md")), cl))
pf_ai_setup(project = d, skills_dir = sk, remove = TRUE, quiet = TRUE)
stopifnot(identical(readLines(file.path(d, "CLAUDE.md")), c("# My project", "keep me")),
          !file.exists(file.path(d, "AGENTS.md")), !dir.exists(file.path(sk, "prefetchr")))
unlink(c(d, sk), recursive = TRUE)
cat("test-ai OK\n")
