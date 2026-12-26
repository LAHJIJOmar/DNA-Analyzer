import streamlit as st
import pandas as pd
from io import StringIO
from Bio.Seq import Seq
from Bio.SeqUtils import gc_fraction
from dna_core import (
    clean_sequence, find_orfs, rank_orfs, find_promoters,
    find_sd_sites, find_rho_independent_terminators, sequence_summary
)

st.set_page_config(page_title="DNA Analyzer", page_icon="🧬", layout="wide")
st.title("🧬 DNA Analyzer 🧬")
st.caption("Application d'analyse bioinformatique des séquences d'ADN — Master BIAM 2026–2027")

DEFAULT_SEQ = """>seq_test_adn
ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAGGCATTAACCGTTACGCGTAG
CTAGCTAGCATCGATCGATCGATGCCATGCTAGCTAGCTAGCATCGATCGATCGATCGTAA"""

with st.sidebar:
    st.header("Paramètres")
    max_mismatches = st.slider("Tolérance des motifs promoteurs (mismatches)", 0, 2, 1)
    min_orf_aa = st.number_input("Longueur minimale ORF (acides aminés)", 1, 5000, 30)
    min_stem = st.slider("Longueur minimale de la tige terminatrice", 4, 12, 5)
    min_poly_t = st.slider("Longueur minimale de poly-T", 3, 12, 5)

uploaded = st.file_uploader("Importer un fichier FASTA ou TXT", type=["fasta", "fa", "txt"])
if uploaded:
    raw_text = uploaded.getvalue().decode("utf-8", errors="replace")
else:
    raw_text = DEFAULT_SEQ

if uploaded or st.checkbox("Utiliser/modifier la séquence de l'énoncé", value=False):
    raw_text = st.text_area("Séquence ADN (FASTA ou séquence brute)", raw_text, height=180)

try:
    seq = clean_sequence(raw_text)
except ValueError as exc:
    st.error(str(exc))
    st.stop()

summary = sequence_summary(seq)
c1, c2, c3, c4 = st.columns(4)
c1.metric("Longueur", f"{summary['length']:,} nt")
c2.metric("GC", f"{summary['gc_percent']:.2f}%")
c3.metric("A", summary["A"])
c4.metric("T", summary["T"])

st.info("Les coordonnées affichées sont en convention biologique 1-based et inclusives. Les ORF sont recherchées sur les six cadres (+1, +2, +3, −1, −2, −3).")

tabs = st.tabs(["Vue générale", "ORF", "Motifs", "Méthodologie"])
with tabs[0]:
    st.subheader("Composition nucléotidique")
    st.bar_chart(pd.DataFrame({"Nucléotide": list("ATGC"),
                               "Nombre": [summary[b] for b in "ATGC"]}).set_index("Nucléotide"))
    st.write(f"**Séquence analysée :** {summary['length']} nucléotides")
    st.write(f"**GC content :** {summary['gc_percent']:.2f} %")

with tabs[1]:
    st.subheader("Open Reading Frames")
    orfs = find_orfs(seq, min_aa=int(min_orf_aa))
    ranked = rank_orfs(orfs)
    st.write(f"Nombre d'ORF répondant au seuil : **{len(orfs)}**")
    if ranked:
        df = pd.DataFrame(ranked)
        st.dataframe(df, use_container_width=True, hide_index=True)
        st.download_button("Télécharger les ORF (CSV)", df.to_csv(index=False).encode("utf-8"),
                           "orfs.csv", "text/csv")
        st.warning("Le classement est heuristique : longueur et contexte SD sont des indices, pas une preuve expérimentale de traduction.")
    else:
        st.warning("Aucune ORF ne satisfait le seuil choisi. Diminuez le seuil pour explorer les ORF plus courtes.")

with tabs[2]:
    st.subheader("Recherche des motifs")
    promoters = find_promoters(seq, max_mismatches=max_mismatches)
    sd = find_sd_sites(seq)
    terminators = find_rho_independent_terminators(seq, min_stem=min_stem, min_poly_t=min_poly_t)
    for label, rows in [
        ("Promoteurs candidats (Box -35 / Box -10)", promoters),
        ("Sites Shine-Dalgarno", sd),
        ("Terminateurs rho-indépendants candidats", terminators),
    ]:
        st.markdown(f"### {label}")
        if rows:
            frame = pd.DataFrame(rows)
            st.dataframe(frame, use_container_width=True, hide_index=True)
            safe = label.lower().replace(" ", "_").replace("/", "_") + ".csv"
            st.download_button(f"Exporter {label} (CSV)", frame.to_csv(index=False).encode("utf-8"), safe, "text/csv")
        else:
            st.write("Aucun motif détecté avec les paramètres actuels.")

with tabs[3]:
    st.subheader("Méthodologie et limites")
    st.markdown("""
- **ORF :** recherche des codons ATG et des codons stop TAA, TAG, TGA dans les six cadres.
- **Reverse strand :** calcul du reverse complement avant l'analyse des trois cadres.
- **Promoteur :** recherche des consensus TTGACA et TATAAT avec une tolérance réglable. Les paires sont retenues si l'espacement entre les deux boîtes est de 15 à 19 nt (hypothèse opérationnelle pour un promoteur bactérien).
- **Shine-Dalgarno :** recherche d'AGGAGG situé à 7–9 nucléotides avant un ATG, selon l'interprétation de l'énoncé comme distance entre la fin du motif SD et le début d'ATG.
- **Terminaison rho-indépendante :** détection heuristique d'une répétition inversée (tige potentielle) suivie d'une région riche en T. Une prédiction informatique ne confirme pas à elle seule la structure secondaire.
- **Interprétation :** la présence de motifs consensus ne prouve pas leur activité biologique. Une validation nécessite des données expérimentales ou des outils complémentaires.
    """)
    st.caption("Application pédagogique de recherche de motifs, non destinée à un diagnostic médical.")


##python -m streamlit run app.py
