# PrimerLab Deployment Guide (GitHub & Streamlit Community Cloud)

This guide explains how to publish **PrimerLab** to GitHub and deploy it publicly on **Streamlit Community Cloud** so the professor can open and use the live web application directly from Google Classroom without installing Python or creating an account.

---

## 1. Repository Readiness Checklist
Ensure the repository root contains:
- `app.py` (Streamlit entry point)
- `modules/` (all Python modules)
- `assets/` (`logo.svg`, `styles.css`)
- `examples/` (`sample.fasta`)
- `.streamlit/config.toml`
- `requirements.txt`

---

## 2. Publish Source Code to GitHub

1. Create a **public** repository on GitHub (e.g., `PrimerLab`), or sign in via `gh auth login`.
2. From inside the `PrimerLab/` directory, initialize Git and push:
   ```bash
   git init
   git branch -M main
   git add .
   git commit -m "Initial release of PrimerLab qPCR primer design and APER platform"
   git remote add origin https://github.com/<your-username>/PrimerLab.git
   git push -u origin main
   ```
   *(Make sure the repository is **Public** so Streamlit Community Cloud can deploy it and users can access it without authentication.)*

---

## 3. Deploy to Streamlit Community Cloud

1. Visit **[https://share.streamlit.io/](https://share.streamlit.io/)** and sign in with your GitHub account.
2. Click **"Create app"** → **"Yep, I have an app"** (or **"Deploy a public app from GitHub"**).
3. Select:
   - **Repository:** `<your-username>/PrimerLab`
   - **Branch:** `main`
   - **Main file path:** `app.py`
4. Click **Advanced settings** and choose **Python 3.12** (or **3.11**).
5. Click **Deploy!**
6. Wait 2–4 minutes while Streamlit Community Cloud installs packages from `requirements.txt` and starts the container.

---

## 4. Verify Public Access (Unauthenticated Session)
1. Open the deployed URL (e.g., `https://<app-name>.streamlit.app`) in an **incognito / private browser window** without logging into Streamlit or GitHub.
2. Confirm the app loads immediately with no login wall.
3. Click **Try Example Sequence** on the Home page.
4. Confirm:
   - Primer3 generates real forward and reverse primers (no probes).
   - APER filtering summary, Top 5 table, and binding map render properly.
   - Ranking & Recommendation page displays Rank 1 explanation and contribution chart.
   - Results & Reports page downloads functional CSV, FASTA, TXT, and PDF files.

---

## 5. Cloud Hosting Limitations to Document
- **App Sleeping:** Free Streamlit Community Cloud apps automatically enter sleep mode after extended inactivity; the first visitor after sleep may wait ~15–30 seconds for the container to wake up.
- **Resource Limits:** Community Cloud free containers provide limited RAM (~1 GB) and shared CPU; PrimerLab caps input sequence length at 50,000 bp and candidate requests at 200 pairs to protect stability.
- **Ephemeral Sessions:** Each user session holds its own isolated `st.session_state`, and all exports (CSV, FASTA, TXT, PDF) are generated in memory (`BytesIO`) to avoid multi-user file collisions.
