\name{pf_ai_setup}
\alias{pf_ai_setup}
\title{Tell AI coding assistants that prefetchr exists}
\description{
AI coding assistants were trained before prefetchr existed, so they will not use it
unless told. \code{pf_ai_setup()} installs a Claude Code skill
(\code{~/.claude/skills/prefetchr/SKILL.md}), which Claude Code loads automatically in
every project whenever a task matches it (large methylation matrices, limma, permutation
tests, IDAT preprocessing, PCA, nested CV). With \code{project}, it also adds a short,
marked block to that folder's \code{CLAUDE.md} and \code{AGENTS.md} (read by Claude Code,
Codex, Cursor, Gemini CLI and others). Running it again updates the block in place;
\code{remove = TRUE} takes everything out again.
}
\usage{
pf_ai_setup(project = NULL, skill = TRUE, files = c("CLAUDE.md", "AGENTS.md"),
            skills_dir = file.path(Sys.getenv("HOME"), ".claude", "skills"),
            remove = FALSE, quiet = FALSE)
}
\arguments{
\item{project}{folder whose CLAUDE.md / AGENTS.md get the block; NULL = none.}
\item{skill}{install (or remove) the Claude Code skill.}
\item{files}{instruction files to write in \code{project}.}
\item{skills_dir}{where Claude Code looks for personal skills.}
\item{remove}{remove the skill and the managed blocks instead.}
\item{quiet}{do not print what was done.}
}
\value{Invisibly, a named character vector: path -> what was done.}
\examples{
d <- tempfile(); dir.create(d)
pf_ai_setup(project = d, skill = FALSE)
pf_ai_setup(project = d, skill = FALSE, remove = TRUE)
}
