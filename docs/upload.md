# Upload without losing the folder structure

Extract the ZIP. Open the directory containing README.md. Keep advanced, chain, docs, results and tests as folders. GitHub Desktop can add this directory as a local repository, commit all source files and publish it. The hidden .github directory contains the test workflow.

Alternatively, create a new empty repository on GitHub, open a terminal at the extracted root and replace YOUR-USERNAME in the URL below.

~~~bash
git init -b main
git add .
git status --short
git commit -m "Add harmonic phonon solver, dimer crossover study and numerical tests"
git remote add origin https://github.com/YOUR-USERNAME/phonon-disorder-transport.git
git push -u origin main
~~~

Review the staged list before committing. Do not force push over an existing project. Check that the figures display in the README and that the chain/transport.py link opens. Clone the published repository into a separate folder and run the documented tests.

Keep the provenance statement. For applications that require personal coding, identify your own changes and describe which calculations you independently implemented and verified.
