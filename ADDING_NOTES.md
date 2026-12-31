# Adding a note

For me and for the AI assistants that work with me.

1. Copy `_template/` to `<topic>/<short-name>/`. Topics are plain folders: `black-holes`, `astronomy`, `cosmology`, `mathematics`. Create a new one when a note needs it.
2. Put in the PDF, its source, the code and the saved results. Every number in the text must come from a file in the folder or from a cited source.
3. Fill in `README.md`. State the status tag honestly. Say what was not checked and where an error is most likely.
4. Name the AI models and what each of them did.
5. Add a row to the table in the main `README.md`, and a line to `run_checks.py` if there is a quick check.
6. A new version replaces the files in the folder. Describe the change under "Versions". Git keeps the old files.
7. A refuted or superseded note stays, with the tag and one sentence on what went wrong.

Before every push, check that the folder contains none of these:

- private letters, reviews sent in confidence, other people's unpublished work;
- PDF files, figures or data that belong to others and may not be redistributed;
- keys, tokens, passwords, local paths, private e-mail addresses, internal instructions for AI agents;
- anything from commercial projects or under a non-disclosure agreement.
