# Maintaining Plot

Plot exists in three places, built from **one** file:

| Place | File | Internet? | How it is made |
|---|---|---|---|
| ETHER `utility/Plot/` | `Plot_online.html` (≈55 KB) | yes | **You edit this file.** |
| ETHER `utility/Plot/` | `Plot.html` (≈2.8 MB) | no | Built automatically from `Plot_online.html`. Do not edit by hand. |
| https://etherplot.github.io | `index.html` | yes | Copied automatically from `Plot_online.html`. |

The workflow `.github/workflows/plot-sync.yml` does the building and copying each time
`Plot_online.html` (or the build script) changes on GitHub.

## Making a change

1. Edit `utility/Plot/Plot_online.html`. To try it, double-click it to open it in a browser.
2. Commit and push to ETHER.
3. Wait 1–2 minutes. On GitHub, the **Actions** tab shows the run "Plot - build offline file
   and update website" with a green tick when it is done. It adds one commit to ETHER
   ("Plot: rebuild offline Plot.html …") and one to the website repository.
4. Run `git pull` before your next change, to get the rebuilt `Plot.html`.

The website shows the change a few minutes after the workflow has finished.

## One-time setup

### 1. Website repository

1. Create a GitHub organization named `etherplot` (free plan).
2. In it, create a **public** repository named `etherplot.github.io`, with a README.
3. Repository **Settings → Pages**: Source "Deploy from a branch", Branch `main`, folder `/ (root)`, **Save**.

### 2. Access token (lets ETHER's workflow write to the website repository)

1. Your profile picture → **Settings → Developer settings → Personal access tokens →
   Fine-grained tokens → Generate new token**.
2. Name: `ether-plot-sync`. Expiration: your choice (GitHub e-mails you before it expires).
3. **Resource owner:** `etherplot`.
4. **Repository access:** Only select repositories → `etherplot/etherplot.github.io`.
5. **Repository permissions → Contents: Read and write.** Nothing else.
6. **Generate token** and copy it (it is shown only once).

If the organization does not appear under "Resource owner", or the token waits for approval:
open the `etherplot` organization → **Settings → Personal access tokens** and allow
fine-grained tokens (approve the request if one is pending).

### 3. Store the token in ETHER

ETHER repository → **Settings → Secrets and variables → Actions → New repository secret**.
Name: `ETHERPLOT_TOKEN`. Secret: paste the token. **Add secret**.

### 4. Allow the workflow to commit to ETHER

ETHER repository → **Settings → Actions → General → Workflow permissions** →
**Read and write permissions** → **Save**.

### 5. First run

ETHER → **Actions** tab → "Plot - build offline file and update website" → **Run workflow**.
When it shows a green tick, https://etherplot.github.io is live a few minutes later.

## When the token expires

The workflow fails at "Check out the website repository". Create a new token (step 2) and
replace the value of the `ETHERPLOT_TOKEN` secret (step 3). Nothing else changes.

## Building Plot.html by hand (optional)

    python3 utility/Plot/build/build_offline.py

Needs Python 3 and internet (it downloads the libraries named in `Plot_online.html`).
The result is reproducible: an unchanged `Plot_online.html` gives a byte-identical `Plot.html`.

## Changing a library version

The four libraries (MathJax, Plotly, jsPDF, svg2pdf) are the `<script src="…">` lines near
the end of `Plot_online.html`. Change the version number in the URL there; the next workflow
run puts the same version into `Plot.html`. Test the online file first.
