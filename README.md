<p align="right">
  <a href="https://github.com/mapengsen/DNAKit/blob/main/README_CN.md">简体中文</a> | <strong>English</strong>
</p>

<p align="center">
  <img alt="DNAKit logo" src="https://raw.githubusercontent.com/mapengsen/DNAKit/main/docs/assets/images/DNAKit-icon.png" width="40%">
</p>

<p align="center">
  <a href="https://github.com/mapengsen/DNAKit/actions/workflows/ci.yml">
    <img src="https://github.com/mapengsen/DNAKit/actions/workflows/ci.yml/badge.svg?branch=main&event=push" alt="CI status">
  </a>
  <a href="https://mapengsen.github.io/DNAKit/en/">
    <img src="https://img.shields.io/badge/docs-GitHub%20Pages-4051b5" alt="Documentation">
  </a>
  <a href="https://www.python.org/downloads/">
    <img src="https://img.shields.io/badge/Python-3.10%2B-3776AB" alt="Python 3.10+">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/blob/main/LICENSE">
    <img src="https://img.shields.io/github/license/mapengsen/DNAKit" alt="MIT license">
  </a>
</p>

<p align="center">
  <a href="https://pypi.org/project/dnakit/">
    <img src="https://img.shields.io/pypi/v/dnakit?include_prereleases=true&label=PyPI&logo=pypi&cacheSeconds=300" alt="PyPI version">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/tree/main/packaging/bioconda">
    <img src="https://img.shields.io/badge/Bioconda-recipe-43B02A?logo=anaconda&logoColor=white" alt="Bioconda recipe">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/tree/main/galaxy/dnakit">
    <img src="https://img.shields.io/badge/Galaxy-wrapper-2C3143?logo=galaxy&logoColor=white" alt="Galaxy wrapper">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/tree/main/packaging/guix">
    <img src="https://img.shields.io/badge/GNU%20Guix-package-A42E2B?logo=gnu&logoColor=white" alt="GNU Guix package">
  </a>
</p>

<p align="center">
  <a href="https://github.com/mapengsen/DNAKit/blob/main/docs/llm_tools/mcp.en.md">
    <img src="https://img.shields.io/badge/MCP-server-1A1A1A?logo=modelcontextprotocol&logoColor=white" alt="MCP server">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/blob/main/docs/llm_tools/skills.en.md">
    <img src="https://img.shields.io/badge/Skills-agent%20workflows-D97757?logo=data:image/svg%2bxml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAyNCAyNCI+PHBhdGggZmlsbD0id2hpdGUiIGQ9Ik0xMyAxIDMgMTRoN2wtMS41IDlMMjAgOS41aC03LjJ6Ii8+PC9zdmc+" alt="Agent Skills">
  </a>
</p>

<p align="center">
  <a href="https://dnakit.mapengsen.asia">
    <img src="https://img.shields.io/badge/Web%20App-online-2EA44F?logo=googlechrome&logoColor=white" alt="Web app">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/blob/main/docs/gui.en.md">
    <img src="https://img.shields.io/badge/GUI-Windows-0078D6?logo=data:image/svg%2bxml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAyNCAyNCI+PHBhdGggZmlsbD0id2hpdGUiIGQ9Ik0wIDBoMTEuNHYxMS40SDB6TTEyLjYgMEgyNHYxMS40SDEyLjZ6TTAgMTIuNmgxMS40VjI0SDB6TTEyLjYgMTIuNkgyNFYyNEgxMi42eiIvPjwvc3ZnPg==" alt="GUI for Windows">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/blob/main/docs/gui.en.md">
    <img src="https://img.shields.io/badge/GUI-macOS-000000?logo=apple&logoColor=white" alt="GUI for macOS">
  </a>
  <a href="https://github.com/mapengsen/DNAKit/blob/main/docs/gui.en.md">
    <img src="https://img.shields.io/badge/GUI-Linux-FCC624?logo=linux&logoColor=black" alt="GUI for Linux">
  </a>
</p>

<p align="center">
  <strong>DNAKit: A Comprehensive Toolkit for Efficient DNA Research</strong>
</p>

# What is DNAKit?

DNAKit is a unified toolkit for DNA analysis. It brings the functions of 284 existing software packages, web services and agent tool collections under one set of conventions and provides 6,698 operations, so researchers and AI agents can use the same functions for a whole analysis, from data download to model training. It is positioned as an "RDKit for DNA." Full documentation, tutorials and API references are at [mapengsen.github.io/DNAKit](https://mapengsen.github.io/DNAKit/en/).

| **6,698** | **12** | **148** | **107** | **48** | **7** |
|:---:|:---:|:---:|:---:|:---:|:---:|
| operations | DNA analysis domains | file formats | public databases | DNA foundation models | interfaces |

# Why DNAKit

- **One set of conventions, no per-tool adapters:** every operation uses the same naming, data formats, return values and error messages, so you no longer write glue code between tools.
- **Install once, use it seven ways:** the [Python API](docs/llm_tools/python_api.en.md), the command line, the [web app](https://dnakit.mapengsen.asia), the [desktop app](docs/gui.en.md), [MCP](docs/llm_tools/mcp.en.md), [Skills](docs/llm_tools/skills.en.md) and the built-in [Agent](docs/llm_tools/agent.en.md) share one implementation and give the same results.
- **DNA tools ready for AI agents:** 6,120 operations can be called through MCP, and 575 workflow Skills are included; the same request gives the same answer in Codex, Claude Code and Gemini CLI.
- **No coding required:** the web app runs in a browser with nothing to install; the desktop app (`dnakit gui`) runs on Windows, macOS and Linux.
- **Every step is traceable:** each operation is one explicit function call, and its inputs, parameters, backend and reference database are recorded so that an analysis can be checked and reproduced.
- **Extend it yourself:** a Python function with type annotations and a docstring is registered as a tool; you can also describe what you need in plain language and let the Agent generate the tool, which is registered after it passes the checks.

# What it can do

| Domain | Operations | Examples |
|:---|---:|:---|
| Data & databases | 692 | Reading, writing and converting 148 file formats such as FASTA, BAM, VCF and BED; querying and downloading from 107 databases such as NCBI, Ensembl, ENCODE and ClinVar |
| Sequence analysis | 251 | Reverse complement, transcription and translation, ORF finding, k-mers and sequence composition, DNA descriptors |
| Alignment & homology | 328 | Sequence alignment, similarity and distance, BLAST homology search |
| Reads & assembly | 566 | Read trimming and quality control, UMI handling, read mapping, genome assembly |
| Variants & clinical | 907 | Variant calling, VEP annotation, ClinVar clinical significance, structural variants |
| Population & GWAS | 680 | Population-genetic statistics, haplotypes and linkage disequilibrium, genome-wide association analysis |
| Genes & expression | 1,009 | Gene annotation and orthologs, expression and enrichment analysis, single-cell and spatial transcriptomics |
| Regulation & epigenome | 666 | Motif scanning, peak analysis, methylation, Hi-C contact matrices |
| Evolution & microbiome | 452 | Phylogenetic trees, dN/dS, pangenomes, metagenomics and taxonomy |
| Design & engineering | 389 | Primer design, melting temperature and thermodynamics, restriction digestion, Golden Gate assembly, CRISPR design |
| Sequence machine learning | 195 | Dataset deduplication, clustering and splitting, fingerprints and features, training property-prediction models |
| DNA foundation models | 233 | Representation extraction, fine-tuning and prediction with 48 models, including AlphaGenome and Evo 2 |

DNAKit also evaluates generated sequences (validity, uniqueness, diversity and novelty) and draws figures (sequence text plots, position highlighting, linear and circular DNA maps, and alignment plots). A further 330 generic operations, such as infrastructure and literature search, fall outside these domains. The full list is in the [function tree](https://mapengsen.github.io/DNAKit/en/api/features/function_tree/).

# Use DNAKit from Python, AI agents and Skills

One installation gives the same functions to Python code, to MCP-capable AI agents and to agent
Skills.

## Python package (PyPI)

```bash
pip install dnakit
```

```python
from dnakit.ops import reverse_complement

print(reverse_complement("AACG"))  # CGTT
```

<p align="center">
  <img alt="Installing DNAKit and calling it from Python" src="https://raw.githubusercontent.com/mapengsen/DNAKit/main/docs/assets/images/readme/python.png" width="60%">
</p>

## MCP server for AI agents

```bash
pip install "dnakit[agent]"
codex mcp add dnakit -- dnakit-mcp     # Codex
claude mcp add dnakit -- dnakit-mcp    # Claude Code
```

The agent finds a function with `search_dnakit_tools`, reads its parameters with
`describe_dnakit_tool` and runs it with `call_dnakit_tool`. The same request gives the same answer
in Codex, Claude Code and Gemini CLI. See the [MCP guide](docs/llm_tools/mcp.en.md).

<p align="center">
  <img alt="The same DNAKit MCP call in Codex, Claude Code and Gemini CLI" src="https://raw.githubusercontent.com/mapengsen/DNAKit/main/docs/assets/images/readme/mcp.png" width="90%">
</p>

## Skills

```bash
dnakit skills install dnakit --agent codex    # or --agent claude-code, --agent cursor
```

DNAKit bundles 575 curated DNA and genomics workflow Skills. Given a question, the agent
searches them, picks a suitable Skill and returns the actual query results. In the example below it
uses the `ensembl-rest` Skill to annotate variant rs7903146, and all five reported fields match
the ClinVar record. See the [Skills guide](docs/llm_tools/skills.en.md).

<p align="center">
  <img alt="An agent answering a variant question through a DNAKit Skill, checked against ClinVar" src="https://raw.githubusercontent.com/mapengsen/DNAKit/main/docs/assets/images/readme/skills.png" width="100%">
</p>

# Web app and desktop app

DNAKit also runs without writing code. The web app and the desktop app share one interface:
sequence tools (descriptors, ORFs, motifs, comparison), dataset tools (deduplication,
train/valid/test split, format conversion, descriptor feature tables), every Agent-callable
function with its equivalent Python and MCP call, and the Skills catalog. In the **Chat** tab
you describe a task in plain language and a language model (DeepSeek, Grok, Qwen, Kimi, or GPT,
Gemini and Claude through OpenRouter, or any OpenAI-compatible API, with your own API key) finds and runs the DNAKit
functions and Skills for you.

**Web app:** open [https://dnakit.mapengsen.asia](https://dnakit.mapengsen.asia) in a browser, with nothing to install. It runs on a shared CPU,
so calls have a time limit and functions that write files, download models or run external
programs are not executed.

**Desktop app:** the same interface in a window on your own computer, without those limits.

| **System** | <img src="https://img.shields.io/badge/-Windows%2010%20%7C%2011-0078D6?logo=data:image/svg%2bxml;base64,PHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCAyNCAyNCI+PHBhdGggZmlsbD0id2hpdGUiIGQ9Ik0wIDBoMTEuNHYxMS40SDB6TTEyLjYgMEgyNHYxMS40SDEyLjZ6TTAgMTIuNmgxMS40VjI0SDB6TTEyLjYgMTIuNkgyNFYyNEgxMi42eiIvPjwvc3ZnPg==" alt="Windows"> | <img src="https://img.shields.io/badge/-macOS-000000?logo=apple&logoColor=white" alt="macOS"> | <img src="https://img.shields.io/badge/-Linux-FCC624?logo=linux&logoColor=black" alt="Linux"> |
|:---|:---:|:---:|:---:|
| **Download the app** | [<img src="https://img.shields.io/badge/Download-.zip-2ea44f" alt="Download DNAKit for Windows">](https://github.com/mapengsen/DNAKit/releases/download/desktop/DNAKit-windows-x64.zip) | [<img src="https://img.shields.io/badge/Download-Apple%20silicon%20.dmg-2ea44f" alt="Download DNAKit for Macs with Apple silicon">](https://github.com/mapengsen/DNAKit/releases/download/desktop/DNAKit-macos-arm64.dmg)<br>[<img src="https://img.shields.io/badge/Download-Intel%20.dmg-2ea44f" alt="Download DNAKit for Intel Macs">](https://github.com/mapengsen/DNAKit/releases/download/desktop/DNAKit-macos-x64.dmg) | [<img src="https://img.shields.io/badge/Download-.tar.gz-2ea44f" alt="Download DNAKit for Linux">](https://github.com/mapengsen/DNAKit/releases/download/desktop/DNAKit-linux-x64.tar.gz) |
| **or install it with pip** | `pip install "dnakit[gui]"` | `pip install "dnakit[gui]"` | `pip install "dnakit[gui-qt]"` |
| **and open it with** | `dnakit gui` | `dnakit gui` | `dnakit gui` |

The downloads need no Python: unpack the file and double-click **DNAKit** (on macOS, drag it to
Applications first). They contain the interface and DNAKit's core functions; functions that need
optional packages, such as deep-learning models, need the pip installation. The apps are not
code-signed, so the first start asks for one confirmation: on Windows click *More info* →
*Run anyway*; on macOS open *System Settings* → *Privacy & Security* and click *Open Anyway*.

Until the next PyPI release, the pip installation is
`pip install "dnakit[gui] @ git+https://github.com/mapengsen/DNAKit"` (Linux: `gui-qt`). The app uses WebView2 on Windows and WebKit on macOS; on Linux it uses
GTK WebKit or the Qt backend, and on a server without a display it opens in a browser. See the
[graphical interface guide](https://github.com/mapengsen/DNAKit/blob/main/docs/gui.en.md).

<p align="center">
  <img alt="DNAKit desktop app" src="https://raw.githubusercontent.com/mapengsen/DNAKit/main/docs/assets/images/gui-window.png" width="80%">
</p>

# Installation and quick start

Install the current release:

```bash
pip install dnakit==0.2.0
```

Install the optional VEP, ClinVar, dbSNP, gnomAD, dN/dS, and Golden Gate
backend with `pip install "dnakit[external-tools]"`.

To expose DNAKit to an MCP-capable Agent, run `pip install "dnakit[agent]"` and configure the
`dnakit-mcp` command in the Agent client.

This source checkout's built-in `run_agent()` also supports optional tool generation, description optimization or compatible implementation repairs, local file result caching/resume, and retrieval from a user-selected knowledge directory (RAG). See the [Agent tutorial](docs/llm_tools/agent.en.md#agent-actions) for configuration and examples; generation and optimization require a writable checkout and explicit permission for side effects.

This source checkout also includes a curated DNA/genomics Skill catalog. Install the checkout
with `python -m pip install -e "."`, then search with `dnakit skills search "variant annotation"`
or install the discovery skill with `dnakit skills install dnakit --agent codex`.
See the [Skills tutorial](docs/llm_tools/skills.en.md) for Claude Code, Cursor, MCP, and citations.
DNAKit code remains MIT; bundled Skills retain their [original licenses and attribution](THIRD_PARTY_NOTICES.md).

This checkout adds [breeding, gene finding, methylation, DNA storage and nanostructure APIs](docs/api/features/38_genomics_extensions.en.md), plus [external analyses and MCP connections](docs/api/features/39_external_genomics.en.md).
Install selected extras locally, for example `python -m pip install -e ".[bio-analysis,genomics-genes,agent]"`.
Original projects, authors and remaining integration gaps are recorded in the [source FAQ](docs/faq/genomics_sources.en.md). The [335-project review](docs/faq/user_catalog.en.md) records every supplied project, duplicate, added interface and deferred dependency.

To contribute to development, clone the repository and create the complete Conda environment:

```bash
conda env create -f environment-dev.yml
conda activate dnakit-dev
```

# Documentation

The complete English documentation is available from the
[DNAKit documentation homepage](https://mapengsen.github.io/DNAKit/en/), including the
[feature tree](https://mapengsen.github.io/DNAKit/en/api/features/function_tree/) and
[FAQ](https://mapengsen.github.io/DNAKit/en/faq/).

# Support and community

**GitHub repository:**

[github.com/mapengsen/DNAKit](https://github.com/mapengsen/DNAKit)

For questions, feedback, or suggestions, see:

- [FAQ](https://mapengsen.github.io/DNAKit/en/faq/)
- [GitHub Issues](https://github.com/mapengsen/DNAKit/issues)

# Additional distribution platforms

The repository provides [Bioconda and GNU Guix recipes](https://github.com/mapengsen/DNAKit/tree/main/packaging)
and a [Galaxy Tool Shed wrapper](https://github.com/mapengsen/DNAKit/tree/main/galaxy/dnakit).
These files target `0.1.1`. Until they are reviewed and published by their respective platforms,
use the PyPI installation method above.

# Changelog

See [CHANGELOG.md](https://github.com/mapengsen/DNAKit/blob/main/CHANGELOG.md) for release notes.

# Citation

The DNAKit project paper has not yet been published. Cite the current version as:

```bibtex
@misc{dnakit,
  title={DNAKit: a unified toolkit for efficient DNA analysis},
  author={Contributors},
  year={2026},
  howpublished={\url{https://github.com/mapengsen/DNAKit}}
}
```

This section will be updated with the paper citation after publication. When using specific algorithms, databases, or optional backends, cite their corresponding sources as well.

The working tree also provides native DNA encodings, generative metrics, statistics and specification-based optimization, plus optional format codecs and specialist alignment/NGS backends. Usage is organized by task in the [feature tutorials](docs/api/features/function_tree.en.md); see [bioinformatics notes](docs/faq/bioinformatics.en.md) for dependencies and implementation details. Install these with `python -m pip install -e ".[bio]"`.
