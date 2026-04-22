# Zenodo Setup Instructions

Follow these steps after pushing the repo to GitHub to get a citable DOI.
**Estimated time: 10 minutes.**

---

## Step 1: Connect Zenodo to GitHub

1. Go to **[zenodo.org](https://zenodo.org)** and click **Log in**.
2. Select **Log in with GitHub** (OAuth, no password needed).
3. Authorize Zenodo to access your GitHub account when prompted.

---

## Step 2: Enable archival for this repository

1. After logging in, go to:
   **[zenodo.org/account/settings/github/](https://zenodo.org/account/settings/github/)**
2. You will see a list of your GitHub repositories.
3. Find **HGO_Para** in the list.
4. Toggle the switch to **ON** (it turns blue).

> Zenodo will now watch this repository. Every new GitHub **Release** will automatically
> trigger Zenodo to create a deposit and assign a DOI.

---

## Step 3: Reserve a DOI (optional but recommended)

Before publishing, you can reserve the DOI to put it in README.md and CITATION.cff:

1. Go to **[zenodo.org/deposit/new](https://zenodo.org/deposit/new)**.
2. Click **"Reserve DOI"** in the top panel.
3. Copy the reserved DOI (format: `10.5281/zenodo.XXXXXXX`).
4. Update these files with the actual DOI:
   - `README.md` — replace `10.5281/zenodo.XXXXXXX` (2 occurrences)
   - `CITATION.cff` — replace the `value:` field under `identifiers:`
   - `.zenodo.json` — add to `related_identifiers` if desired
5. Commit and push these changes before creating the release.

---

## Step 4: Create the GitHub release

1. On GitHub, go to your repo: **https://github.com/chintan-dshel/HGO_Para**
2. Click **"Releases"** in the right sidebar.
3. Click **"Create a new release"**.
4. Fill in:
   - **Tag:** `v1.0.0`
   - **Release title:** `Initial release — HGO identifiability paper`
   - **Description:** (paste the abstract or a brief summary)
5. Click **"Publish release"**.

---

## Step 5: Verify the Zenodo deposit

1. Go back to **[zenodo.org/account/settings/github/](https://zenodo.org/account/settings/github/)**.
2. Click on **HGO_Para** — you should see the `v1.0.0` release listed.
3. Click the release link to open the Zenodo deposit.
4. Confirm the DOI is assigned (shown at the top of the deposit page).

---

## Step 6: Update files with the actual DOI

1. Copy the DOI from the Zenodo deposit page (format: `10.5281/zenodo.XXXXXXX`).
2. Replace `XXXXXXX` in:
   - `README.md` (badge URL and BibTeX entry)
   - `CITATION.cff` (`identifiers` section)
   - `.zenodo.json` (if you want to include it)
3. Commit and push:
   ```bash
   git add README.md CITATION.cff .zenodo.json
   git commit -m "Add Zenodo DOI for v1.0.0"
   git push
   ```
4. **You do not need to create a new release for this.** The DOI points to the
   v1.0.0 snapshot, which is already correct. The metadata in the live repo just
   needs to match.

---

## Step 7: Add the paper DOI (after preprint/publication)

When the paper is posted to bioRxiv or published:

1. Add the DOI to `.zenodo.json` under `related_identifiers`:
   ```json
   {
     "scheme": "doi",
     "identifier": "10.XXXX/...",
     "relation": "isSupplementTo",
     "resource_type": "publication-preprint"
   }
   ```
2. Update the **Citation** section in `README.md` with the paper DOI.
3. Commit, push, and optionally create a new Zenodo release.

---

## Checklist

- [ ] Logged in to Zenodo with GitHub OAuth
- [ ] HGO_Para toggled ON in Zenodo GitHub settings
- [ ] DOI reserved (optional) and inserted into README.md + CITATION.cff
- [ ] GitHub release v1.0.0 published
- [ ] Zenodo deposit confirmed with DOI assigned
- [ ] Actual DOI committed back to repo
- [ ] Author name/ORCID filled in (README.md, CITATION.cff, .zenodo.json)

---

## Troubleshooting

| Problem | Fix |
|---------|-----|
| HGO_Para not visible in Zenodo GitHub list | Click "Sync now" on the GitHub settings page; it can take a few minutes |
| Zenodo deposit not created after release | Check that the toggle is ON before creating the release, not after |
| Deposit missing files | Zenodo ingests the GitHub release ZIP — all committed files are included |
| DOI not showing immediately | Zenodo can take up to 5 minutes to process a new deposit |
