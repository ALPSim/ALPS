# Command-line tools

Each directory owns its command sources and installation rules. C++ commands
install in the `tools` component; `alps-xml`, its aliases and the deprecated
XML helpers install in `xml`. `pconfig` links
`ALPS::utilities`; other C++ commands use `ALPS::alps`.

Parameter tools retain the legacy `alps::Parameters` grammar, job generation and
seeding. CLI integration tests and fixtures live in `tests/cli/`.

`fcidump/` owns `alps2fcidump`. `archive/` owns `txt2archive`, `xml2archive` and the optional SQLite `archive`
command. `xml/` provides `alps-xml` for plotting, conversion and extraction;
see [XML resources and tools](#xml-resources-and-tools).

`xml/` also installs the historical command names as aliases of `alps-xml`,
generated from `xml/legacy-alias.in`. It also installs two deprecated helpers
without an `alps-xml` equivalent: `xslttransform` and
`use_local_stylesheet`. They warn on standard error; remove them once the
deprecation period ends.

## XML resources and tools

Installed programs use `share/alps/xml`. CTest supplies the source resources automatically; when running an uninstalled native program directly, set `ALPS_XML_PATH` to the absolute path of `src/alps/resources/`.

Unix application builds install `alps-xml`, which requires Python 3 and `xsltproc` on `PATH`. With the SDK's `bin` directory on `PATH`, use `alps-xml --help`, or, with your own result files:

```sh
alps-xml plot text results.plot.xml
alps-xml convert html simulation.out.xml --output results.html
alps-xml extract text plot-definition.xml task*.out.xml --output measurements.txt
```

Plot/extraction formats are `text`, `html`, `gnuplot`, `matplotlib` and `grace`; conversion supports `text` and `html`. The `xml` installation component includes the command and resources. Python wheels provide the same `alps-xml` command without requiring `xsltproc`.

The historical command names remain installed in the same `xml` component as aliases of `alps-xml`, with identical output. New scripts and documentation should use `alps-xml`.

| Historical name | `alps-xml` command |
| --- | --- |
| `plot2text`, `plot2html`, `plot2gp`, `plot2mpl`, `plot2xmgr` | `alps-xml plot text`, `html`, `gnuplot`, `matplotlib`, `grace` |
| `convert2text`, `convert2html` | `alps-xml convert text`, `html` |
| `extracttext`, `extracthtml`, `extractgp`, `extractmpl`, `extractxmgr` | `alps-xml extract text`, `html`, `gnuplot`, `matplotlib`, `grace`. The earlier shell versions of these exited successfully with empty output |

Wheels install `plot2text`, `plot2gp`, `plot2xmgr` and `convert2text` as aliases in the same way.

Two shell helpers have no `alps-xml` equivalent. They still work, but each prints a deprecation warning, and they will be removed in a future release:

| Deprecated helper | Replacement |
| --- | --- |
| `xslttransform` | `xsltproc stylesheet.xsl input.xml` |
| `use_local_stylesheet` | `alps-xml convert html` writes viewable HTML. Default task output already refers to a local `ALPS.xsl` |

`archivecat` has been removed; `alps-xml extract` reads task files directly.

Application builds also retain the archive-producing commands in the `tools`
installation component:

```sh
txt2archive --xaxis T --yaxis Energy --with-error measurements.txt > results.archive.xml
xml2archive simulation.in.xml > results.archive.xml
```

`txt2archive` reads x/y columns, with an optional third error column;
`xml2archive` collects a master JOB XML file's task results. These operations
produce archive XML rather than render it. If SQLite development headers and
libraries are available at configure time, the `archive` tool is also built.
It retains its existing SQLite schema and `install`, `append`, `rebuild`, `list`
and `plot` commands; existing databases can be reopened without conversion.
Use `archive --help` for its options. The SDK libraries do not depend on SQLite.
