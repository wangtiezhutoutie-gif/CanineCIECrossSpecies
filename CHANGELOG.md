# Changelog

## v1.1.1

- Added a standalone, cross-platform Supplementary Figure 4 generator using the final corrected Source Data v1.1.0 tables.
- Added strict SHA-256, schema and scientific-value gates that reject historical or modified Figure 4 inputs.
- Added SVG, PDF, PNG and LZW-compressed 300-dpi TIFF export from one validated plotting workflow.
- Corrected the Supplementary Figure 4 entries in `FigureSourceMapping.csv` so they reference the generator that actually builds the figure.
- Added figure-specific dependencies and reproduction instructions.
- Left the statistical analyses, numerical Source Data, integrated evidence classifications and previous release tags unchanged.

## v1.1.0

- Added the final Figure 1 V3 plotting workflow.
- Added configurable scripts for frozen-coordinate extraction, the documented human visualization-only UMAP and recovered-cell composition.
- Added Figure 1 panel-level provenance to the Methods and Figure Source mappings.
- Documented the independent species embedding spaces and the descriptive scope of the composition panel.
- Preserved all v1.0.0 formal analysis scripts and the immutable `v1.0.0` tag.

## v1.0.0

- Initial public code and environment-metadata release.
