# =============================================================================
# TethysClimateData manuscript build
#
#   make            build TethysClimateData.pdf
#   make pdf        build the PDF
#   make html       build a standalone HTML version
#   make docx       build a Word version
#   make test       run the Julia test suite
#   make figures    render the demonstration figures (media/generate_figures.jl)
#   make data       fetch the declared data sources into the shared lakehouse
#                   (SOURCES=a,b restricts; ALL=1 includes account sources)
#   make cube       assemble the regional cube (CUBE_CONFIG=path/to/cube.toml)
#   make view       open the PDF
#   make clean      remove LaTeX and pandoc intermediates
#
# Requirements: Julia (tests and figures), pandoc, and a LaTeX installation
# providing pdflatex (for the PDF target).
# =============================================================================

PAPER      = TethysClimateData
MD         = $(PAPER).md
PDF        = $(PAPER).pdf
HTML       = $(PAPER).html
DOCX       = $(PAPER).docx
BIB        = references.bib
PROJECT    = .

PANDOC      ?= pandoc
PDFENGINE   ?= pdflatex
JULIA       ?= julia

# `make data` sources: comma-separated manifest keys; empty means every
# buildable source. `ALL=1` includes the ones that need a Copernicus account.
SOURCES     ?=
ALL         ?=

# Cube TOML for `make cube`. Required by that target.
CUBE_CONFIG ?=

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE)
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

.PHONY: all pdf html docx test figures data cube view clean

all: pdf

test:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.test()"

figures:
	$(JULIA) --project=$(PROJECT) media/generate_figures.jl

# Download and register the declared data sources. Each one is acquired by
# `fetch_input` and stored at its medallion path under the shared lakehouse
# root declared in default_storage.toml, so a second run reuses the cache.
data:
	$(JULIA) --project=$(PROJECT) scripts/assimilate_data.jl $(if $(SOURCES),--sources=$(SOURCES),) $(if $(ALL),--all,)

# Assemble the regional environmental cube from a cube TOML.
cube:
	$(JULIA) --project=$(PROJECT) scripts/assimilate_data.jl --cube=$(CUBE_CONFIG)

pdf: $(PDF)

$(PDF): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_PDF) --output=$(PDF)

$(HTML): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_HTML) --output=$(HTML)

$(DOCX): $(MD) $(BIB)
	$(PANDOC) $(MD) $(PANDOC_COMMON) --to=docx --output=$(DOCX)

html: $(HTML)
docx: $(DOCX)

ifeq ($(OS),Windows_NT)
view: $(PDF)
	powershell -NoProfile -Command "Start-Process '$(PDF)'"

clean:
	powershell -NoProfile -Command "Remove-Item -Force -ErrorAction SilentlyContinue *.aux, *.bbl, *.bcf, *.blg, *.log, *.out, *.run.xml, *.spl, *.toc, *.lof, *.lot, *.fls, *.fdb_latexmk"
else
view: $(PDF)
	xdg-open $(PDF)

clean:
	rm -f *.aux *.bbl *.bcf *.blg *.log *.out *.run.xml *.spl *.toc *.lof *.lot *.fls *.fdb_latexmk
endif
