# =============================================================================
# TethysBathy manuscript build
#
#   make            build TethysBathy.pdf
#   make pdf        build the PDF
#   make html       build a standalone HTML version
#   make docx       build a Word version
#   make test       run the Julia test suite
#   make figures    render the demonstration figures (media/generate_figures.jl)
#   make data       download, standardize and assimilate the registered data sets
#   make sources    print the source registry
#   make repo       describe the local bathymetry repository
#   make view       open the PDF
#   make clean      remove LaTeX and pandoc intermediates
#   make pull       fetch and merge the latest changes from GitHub
#   make push       upload local commits to GitHub
#
# Requirements: Julia (tests and figures), pandoc, and a LaTeX installation
# providing lualatex (for the PDF target).
# =============================================================================

PAPER      = TethysBathy
MD         = $(PAPER).md
PDF        = $(PAPER).pdf
HTML       = $(PAPER).html
DOCX       = $(PAPER).docx
BIB        = references.bib
PROJECT    = .

PANDOC      ?= pandoc
PDFENGINE   ?= lualatex
JULIA       ?= julia

# ---- Data acquisition and assimilation --------------------------------------
# REGION is lon_min,lon_max,lat_min,lat_max. Sources are registry keys; a
# file-backed source (gebco, multibeam, gshhg, trackline) also needs an entry
# in DATA_PATHS (key=path,...). Mixing vertical datums requires an explicit
# offset for every datum, for example:
#   make data DATA_SOURCES=etopo,nwa DATA_DATUM_OFFSETS="MSL=0.0,Chart Datum=1.5"
REGION             ?= -67,-57,42,47
RESOLUTION_ARCSEC  ?= 60
# One vertical datum by default. Adding etopo or chs requires
# DATA_DATUM_OFFSETS for every datum involved.
DATA_SOURCES       ?= nwa,natural_earth
DATA_KEY           ?= shelf_bathymetry
COASTLINE_KEY      ?= coastline
DATA_BLEND         ?= priority
DATA_DATUM_OFFSETS ?=
DATA_PATHS         ?=
DATA_FLAGS         ?=

DATA_ARGS = --region="$(REGION)" \
            --resolution-arcsec=$(RESOLUTION_ARCSEC) \
            --sources="$(DATA_SOURCES)" \
            --key=$(DATA_KEY) --coastline-key=$(COASTLINE_KEY) \
            --blend=$(DATA_BLEND) \
            $(if $(strip $(DATA_PATHS)),--paths="$(DATA_PATHS)",) \
            $(if $(strip $(DATA_DATUM_OFFSETS)),--datum-offsets="$(DATA_DATUM_OFFSETS)",) \
            $(DATA_FLAGS)

PANDOC_COMMON = --from=markdown+tex_math_dollars+tex_math_single_backslash --citeproc --bibliography=$(BIB)
PANDOC_PDF    = $(PANDOC_COMMON) --standalone --pdf-engine=$(PDFENGINE)
PANDOC_HTML   = $(PANDOC_COMMON) --standalone --to=html5 --mathjax --embed-resources

.PHONY: all pdf html docx test figures data sources repo view clean push pull

all: pdf

test:
	$(JULIA) --project=$(PROJECT) -e "using Pkg; Pkg.test()"

figures:
	$(JULIA) --project=$(PROJECT) media/generate_figures.jl

# ---- Data acquisition and assimilation --------------------------------------

# Acquire every requested source and assimilate the gridded and coastline sets.
# Add DATA_FLAGS=--dry-run to print the plan without writing.
data:
	$(JULIA) --project=$(PROJECT) scripts/build_data.jl $(DATA_ARGS)

# Registry and repository introspection.
sources:
	$(JULIA) --project=$(PROJECT) -e "using TethysBathy; describe_bathy_sources()"

repo:
	$(JULIA) --project=$(PROJECT) -e "using TethysBathy; describe_repository(BathyRepository())"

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

# =============================================================================
# Git synchronization
# =============================================================================

pull:
	git pull

push:
	git push
