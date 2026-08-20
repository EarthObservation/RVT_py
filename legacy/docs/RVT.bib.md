# RVT bibliography (Zotero 10 -> docs/RVT.bib)

This project uses a BibTeX file for Sphinx/Read the Docs.

- Output file used by the documentation build: docs/RVT.bib
- Notes / instructions file (this document): docs/RVT.bib.md

## Important: use BibTeX, not BibLaTeX

The RTD build parses docs/RVT.bib via sphinxcontrib-bibtex / pybtex.
pybtex expects plain BibTeX names like:

    author = {Hill, Ross A. and Ford, Andrew}

It cannot parse BibLaTeX structured names like:

    author = {family=Hill, given=Ross, prefix=a., useprefix=false}

So in Zotero you must export as BibTeX (or Better BibTeX) and avoid BibLaTeX / Better BibLaTeX.

## One-time setup (recommended): create an automatic export

This is the most reliable workflow: Zotero writes docs/RVT.bib automatically whenever items change.

1. In Zotero 10, select the library or collection you want to export.
2. Right-click -> Export Collection... (or use File -> Export Library...).
3. Set Format to Better BibTeX (or plain BibTeX).
4. Enable Keep updated.
5. Choose the output path: docs/RVT.bib

After this, the export is listed under Better BibTeX -> Automatic export.

## How to check / manage automatic exports

1. Zotero: Edit -> Settings... (or Preferences...)
2. Open the Better BibTeX tab
3. Find the Automatic export section
4. Use the dropdown at the top to browse all configured auto-exports.

Things to verify:

- There is an entry whose Output file is exactly docs/RVT.bib
- The entry Format is Better BibTeX (or BibTeX)
- There is no auto-export writing to docs/RVT.bib using (Better) BibLaTeX

If you find a wrong one:

- Select it in the dropdown
- Click Remove
- Re-create it using the steps in One-time setup above

## Quick sanity checks

### 1) Does Zotero update the file?

- Note the Modified time of docs/RVT.bib in File Explorer.
- Change any item in the exported collection (e.g., add/remove a tag).
- Wait about 5 to 10 seconds.
- The modified time should update.

### 2) Is the exported file compatible with Sphinx/RTD?

Search in docs/RVT.bib for BibLaTeX structured-name fields:

- family=
- given=
- prefix=
- useprefix=
- given-i=

If any of these appear in author fields, the export format is wrong.

## Troubleshooting

### Better BibTeX is not in the Tools menu

That is OK. In Zotero 10 it can still appear as:

- an Export format (e.g. Better BibTeX, Better BibLaTeX)
- a Better BibTeX tab under Settings/Preferences

### I still get family=... in the exported file

This almost always means one of:

- You exported using (Better) BibLaTeX.
- You have an existing automatic export still writing BibLaTeX to the same output file.

Fix:

- Remove the wrong auto-export in Better BibTeX settings.
- Recreate a new auto-export using Better BibTeX to docs/RVT.bib.
