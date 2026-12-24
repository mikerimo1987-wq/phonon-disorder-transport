# Publish without flattening the project

Extract the archive once. Open the directory that contains README.md. Keep spinodal, results, docs and tests as directories. The generated HTML viewer is in results. The .github directory is hidden on some systems and contains optional continuous integration.

For a new repository, create an empty repository on GitHub first, without a default README. Open a terminal in the extracted project directory and replace the remote URL below with the URL of your new empty repository.

~~~bash
git init -b main
git add .
git status --short
git commit -m "Add phase-field simulation, verification and reference results"
git remote add origin https://github.com/YOUR-USERNAME/lithium-phase-field.git
git push -u origin main
~~~

Review the staged file list before committing. Do not force push over an existing repository. Alternatively, use GitHub Desktop to add the extracted folder as a repository, commit the files and publish it.

Verify the published copy by opening the README figure and the spinodal/model.py link. Clone it into a clean directory and follow the test instructions. If importing spinodal fails, confirm that the package was uploaded as a directory.

Describe your own contribution accurately. Keep the AI-assistance and synthetic-data disclosures visible. A useful contribution log includes the question you chose, changes you wrote, a prediction made before running them, the observed result, and any explanation for a discrepancy.
