# DNA-Analyzer

## Lancer l'application
1. Installer Python 3.10 ou plus récent.
2. Ouvrir un terminal dans le dossier du projet.
3. Créer un environnement virtuel (recommandé) :
   - Windows : `py -m venv .venv`
   - Activation : `.venv\\Scripts\\activate`
4. Installer les dépendances : `python -m pip install -r requirements.txt`
5. Lancer : `python -m streamlit run app.py`

## Modules
- `app.py` : interface Streamlit.
- `dna_core.py` : fonctions bioinformatiques.
- `data/sequence_adn.fasta` : séquence fournie dans l'énoncé.

## Conventions et limites
- Coordonnées en 1-based inclusives sur la séquence initiale.
- ORF définie ici comme ATG suivi du premier codon stop en phase, sur chacun des six cadres.
- Le classement ORF est heuristique, pas une probabilité validée de traduction.
- Le couple de boîtes promotrices utilise un espacement opérationnel de 15–19 nt ; cette hypothèse doit être justifiée dans le rapport.
- La détection de terminateurs rho-indépendants est heuristique (répétition inversée + poly-T).
- Les motifs consensus et les prédictions in silico ne prouvent pas une activité biologique.
