# PhD thesis analysis code

Python scripts, Jupyter notebooks and ImageJ macros used for the analyses in the thesis.
Data, images and manuscript files are not included (see `.gitignore`, which whitelists the tracked files).

Notebooks are stored without outputs. After cloning, register the strip filter once:

```
git config filter.nbstrip.clean "python tools/nbstrip.py"
git config filter.nbstrip.required true
```
