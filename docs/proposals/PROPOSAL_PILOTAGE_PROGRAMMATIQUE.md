# PROPOSITION — Canal de pilotage programmatique de l'application (mode headless)

> ⏸️ **DIFFÉRÉ — verdict packet round8 (2026-11-03), séquençage opérateur 2026-11-02 confirmé** : recouvert par le canal drive/MCP existant (12 outils, watchtower, dock). Le contrat d'injection testServer §5 reste la référence officielle (STATUS.md garde C13). **Résidu de production extrait** : défaut CellChat étiquette « 0 » (§9 défaut 2 — 0 garde mesurée dans `sc_communication_engine.R`/`sc_communication_input.R`) → à router vers le backlog SC/communication. Bannière 2026-11-05 (passe B0-bis).

> **Statut : PROPOSITION NON IMPLÉMENTÉE.** Rien de ce document n'est codé.
> Il est rédigé pour arbitrage (utilisateur + orchestrateur). *(historique — voir verdict ci-dessus)*
>
> **Date** : 2026-09-15 · **Auteur** : agent (WorkBuddy)
> **Référence** : roadmap utilisateur « POST-RELEASE 1 : architecture de
> pilotage programmatique & de bout en bout » + son annexe technique.
> **Source de vérité** : `docs/STATUS.md`. Ce fichier ne décrit **que** la
> proposition ; il ne fait pas foi sur l'état.
>
> ⚠️ Ce fichier vit dans `docs/`, **non versionné** (décision 2026-09-15) :
> il est exclusivement destiné à l'agent et au développement.

---

## 0. Résumé exécutif

Remplacer la validation par clics simulés / navigateur par un **canal
programmatique** : l'agent lance un script R qui ouvre un **module** Shiny avec
`shiny::testServer()`, injecte les entrées directement dans le graphe réactif,
inspecte les **objets** (pas des images) et écrit un **bilan sur disque** que
l'agent relit.

Le besoin est **mesuré, pas supposé** : deux défauts du moteur CellChat
(`35ae9e1`) étaient invisibles à 5 103 tests unitaires parce que le **câblage
réactif n'était jamais exécuté**.

La roadmap proposée est **correcte dans ses principes** mais **quatre points
tels qu'écrits ne fonctionneront pas sur ce dépôt** (§3.2). Elle doit être
réorientée : **par module** et non sur l'app entière, et en **étendant le
serveur MCP déjà présent** plutôt qu'en ajoutant `{mcptools}`.

---

## 1. Pourquoi — le trou que ça bouche (mesuré)

| Fait | Mesure |
|---|---|
| Tests unitaires du dépôt | **5 408 PASS / 0 FAIL / 0 ERROR / 1 SKIP** (suite complète ~11 min) — **re-mesuré 2026-09-16** (`STATUS.md` [§2ba](../archive/STATUS_JOURNAL.md).d) ; l'ancien chiffre « 5 103 / ~37 min » est **périmé** |
| Couverture **bout en bout** réelle | **18 assertions** sur 4 domaines (`test-shinytest2-*`) — ⚠️ elles étaient **intégralement sautées** jusqu'au 2026-09-16 (fausse cause « Chrome absent », cause réelle = locale du processus enfant) |
| Tests qui exécutent le câblage réactif réel | **quasi aucun** |
| Défauts CellChat trouvés en production le 2026-09-15 | **2** (voir ci-dessous) |

**Défaut 1** — `createCellChat()` recevait `group.by = cellchat_input$group_by`,
un nom absent de `$meta` (qui ne contient que `Cell` + `labels`). Le moteur ne
marchait que si la colonne d'identités s'appelait littéralement `labels`.
Corrigé dans `35ae9e1`.

**Défaut 2** — `CellChat:::setIdent()` fait :
```r
object@idents <- as.factor(object@meta[[ident.use]])
if ("0" %in% as.character(object@idents)) stop("Cell labels cannot contain `0`! ")
```
Or `seurat_clusters` est **0-indexé** ⇒ cas courant, pas cas limite. **Non
corrigé.**

**Le point clé** : le test « objet CellChat réel » utilisait
`cellchat_input_from_matrix(...)` **sans** `group_by` → valeur par défaut
`"labels"` → le seul cas qui marche. **Il validait l'accident, pas le contrat.**
Aucun test unitaire ne pouvait voir le défaut 2 non plus : il vit dans le
branchement UI ↔ moteur.

⇒ **Un canal qui exécute réellement le graphe réactif aurait attrapé les deux.**

---

## 2. État des lieux mesuré (ce qui existe DÉJÀ)

| Élément | État |
|---|---|
| `shiny::testServer()` | **déjà utilisé** : `test-mod-geo.R`, `test-rdata-picker-module.R` |
| Tests shinytest2 / chromote | `test-shinytest2-*` — seuls tests réellement « bout en bout ». ⚠️ **« flake chromote » = faux diagnostic** (2026-09-13 → 2026-09-16) : la cause était la **locale du processus enfant** (`LC_ALL=C.UTF-8`). Corrigé ⇒ **18 PASS / 0 SKIP** (`STATUS.md` [§2ba](../archive/STATUS_JOURNAL.md)). Ils ne flakent **plus** — un skip e2e est désormais une vraie régression. ⚠️ Ne **jamais** lancer deux suites en parallèle : contention du port Chrome |
| Serveur MCP | **`scripts/mcp_server.R` existe** (STATUS §2p), fonctionnel mais **hors roadmap** |
| Paquets MCP dans `renv.lock` | **exclus par convention** |
| Lancement de l'app | `app.R` se termine par `shinyApp(ui, server)` en top-level |
| Modules | 65 fichiers dans `modules/` |

---

## 3. Évaluation de la roadmap proposée

### 3.1 Objectif 1 — `testServer()` exclusif, zéro navigateur → **RETENU**

Correct, et déjà partiellement en place. Deux nuances :

- **Périmètre par module, pas app entière.** Un `testServer()` sur l'app
  complète source toute la pile et initialise 6 daemons mirai : lent et fragile.
  Un `testServer()` **par module** est rapide et isolable.
- **Le sort des `test-shinytest2-*` doit être tranché** (décision 3, §8) : ce
  sont aujourd'hui les seuls tests de bout en bout ; les supprimer sans
  remplacement perdrait une couverture réelle.

### 3.2 Objectif 2 — `run_pipeline_direct.R` → **4 points ne fonctionnent pas tels qu'écrits**

| # | Écrit dans la roadmap | Réalité sur ce dépôt |
|---|---|---|
| 1 | `source("app.R")` | `app.R` finit par `shinyApp(ui, server)` en top-level ⇒ le `source()` **lance l'app et bloque**. Utiliser la forme par chemin `testServer("app.R", …)`, ou restructurer `app.R` pour exposer un objet. |
| 2 | `session$setInputs(file = "chemin.csv")` | Un `fileInput` vaut un **data.frame** (`name`, `size`, `type`, `datapath`), pas une chaîne. Passer un chemin nu ne marche pas. |
| 3 | `session$setInputs(bouton = TRUE)` | Un `actionButton` est un **compteur**. `TRUE` → 1 déclenche **une seule fois** ; re-déclencher suppose d'incrémenter (1, puis 2). |
| 4 | `output$dl$content("sortie.pdf")` | Un `downloadHandler` ne s'expose pas ainsi ; il faut `session$getDownload(...)` (API à confirmer). **Spike requis.** |

Le squelette reste bon : ce sont ces quatre points qu'il faut corriger.

### 3.3 Objectif 3 — MCP via `{mcptools}` → **À RÉORIENTER**

- `{mcptools}` serait une **nouvelle dépendance** ⇒ justification documentée
  obligatoire, et les paquets MCP sont **exclus** de `renv.lock` par convention.
- **`scripts/mcp_server.R` existe déjà.** Règle 3 du dépôt : **étendre, ne pas
  dupliquer.** La proposition est donc d'y greffer les outils plutôt que
  d'introduire `mcptools`.
- Canal de repli, qui marche **aujourd'hui** et ne demande aucune dépendance :
  `Rscript <outil>.R` → bilan écrit sur disque → l'agent le lit. C'est déjà
  comme cela que l'agent travaille ici.

### 3.4 Objectif 4 — reactlog / injection console → **À ADAPTER**

- `options(shiny.reactlog = TRUE)` n'est utile que si le graphe est **exporté** ;
  headless, il ne fait qu'enregistrer (la visualisation exige un navigateur).
- L'agent n'a **pas de console RStudio** : son canal est `Rscript` + fichiers.
  Le contrat « injecter à la main dans la console » doit être traduit en
  « exécuter un script dédié qui injecte, puis lire le bilan ».

### 3.5 Annexe — validation des plots sans capture → **PRINCIPE CORRIGÉ (mesuré)**

Le principe (inspecter l'objet `ggplot`, `ggsave` seulement pour revue humaine)
reste le bon objectif — **mais il est inatteignable par `output$id`**, ce qui a
été **mesuré** le 2026-09-15 : dans `testServer()`, un `renderPlot` s'expose sous
la forme

```r
list(src = "data:image/png;base64,iVBORw0KGgo…",   # le PNG rendu
     width = 600, height = 400, alt = "Plot object", coordmap = …)
```

c'est-à-dire **une image** — exactement ce que cette annexe voulait éviter. Et ce
n'est pas propre aux plots sous `tryCatch` : **tout** `renderPlot` se comporte
ainsi.

Conséquence directe sur le détecteur de sentinelle. Plusieurs `renderPlot` du
dépôt attrapent leurs erreurs et renvoient un **plot sentinelle** :

```r
tryCatch(<plot>, error = function(e) ggplot() +
  annotate("text", x = 1, y = 1, label = paste("Erreur:", conditionMessage(e)), colour = "red") +
  theme_void())
```

— motif présent à **18 endroits dans 13 fichiers** (mesuré : `theme_void()`).
Un validateur qui se contente de « `output$id` est bien une liste avec un `src` »
répondra **OK alors que l'application affiche une erreur**. La sentinelle n'est
détectable qu'en inspectant l'objet `ggplot` — donc **seulement si la logique du
plot est exposée dans une fonction nommée**, que le harnais appelle directement.

⇒ **Règle de convention à faire respecter en Phase B0** : tout `renderPlot` avec
`tryCatch` doit exposer sa logique dans une fonction / `reactive()` nommée,
jamais inline. Les deux modules de l'onglet « Réseau » illustrent déjà les deux
cas : `mod_bulk_pathways.R` (`.network_plot_fn()` ✔) et `mod_sc_pathways.R`
(inline ✘). Ça sert autant le harnais que la lisibilité.

⇒ C'est bien la classe de panne rencontrée le 2026-09-15 (`'arg' doit être un de
…` dans l'onglet Réseaux, cf. STATUS §2au) — dont la **cause réelle est
désormais établie** : `choices` nommé inversé, corrigé et gardé par **C13**.

---

## 4. Architecture proposée

```
Agent ──► Rscript tools/run_module_check.R <module> <scénario>
              │  (racine du projet, locale fr_FR.UTF-8)
              ▼
         source de l'environnement app (global.R, R/, module)
              ▼
         shiny::testServer(<serveur du module>, {
             session$setInputs(...)          # injection, aucun clic
             <assertions sur output$*>
             <détection du plot sentinelle>
         })
              ▼
         bilan écrit dans un FICHIER (jamais stdout) ──► lu par l'agent
```

Sorties **nécessaires** du harnais :
1. un bilan lisible (`outils`/`tests`, PASS/FAIL par scénario) ;
2. le texte exact de toute erreur interceptée ;
3. sur échec, un code de sortie non nul.

---

## 5. Contrat d'injection — à valider par spike

| Entrée Shiny | Injection correcte | Statut |
|---|---|---|
| `fileInput` | `data.frame(name=, size=, type=, datapath=)` | certain |
| `actionButton` | entier **compteur** (1, puis 2 pour re-cliquer) | certain |
| `selectInput` / `radioButtons` | la **valeur** du vecteur `choices` — **jamais le libellé**, y compris quand `choices` est nommé (le nom n'est qu'affiché ; Shiny renvoie la valeur) | certain |
| `numericInput` / `sliderInput` | numérique | certain |
| `downloadHandler` | **`output$id` retourne directement le CHEMIN du fichier temporaire** — `session$getDownload()` n'existe pas dans `testServer()` (c'est une méthode de `shinytest2::AppDriver`). **Mesuré le 2026-09-15.** | **certain** |
| `renderPlot` | `output$id` retourne le **PNG rendu**, pas l'objet : `list(src="data:image/png;base64,…", width=600, height=400, alt=…, coordmap=…)`. **Jamais le `ggplot`** — pour TOUS les `renderPlot`, pas seulement ceux sous `tryCatch`. **Mesuré le 2026-09-15.** | **certain** |
| `renderDT` / `renderTable` | `renderTable` → le HTML (`character`), mesuré. `renderDT` non mesuré | `renderDT` = **SPIKE** |

**Spike B0 : les 3 lignes SPIKE de ce tableau sont déjà tranchées** (mesures du
2026-09-15, cf. §3.5 pour la conséquence). Ce qui reste à faire en B0 n'est donc
plus « confirmer le contrat d'injection », mais **choisir le point d'injection
des plots** : puisque `output$id` ne rend que le PNG, la logique de plot doit
être exposée dans une **fonction nommée** que le harnais appelle directement —
c'est la seule façon d'inspecter un `ggplot` *et* de détecter la sentinelle.

---

## 6. Pièges du dépôt à encapsuler dans le harnais

1. **Toujours lancer R depuis la racine** (renv s'active au démarrage).
2. **`Sys.setlocale("LC_CTYPE", "fr_FR.UTF-8")`** avant tout `parse()` de source
   UTF-8 — sinon R ne peut pas parser certaines sources du dépôt (STATUS §2as).
3. **Écrire les bilans dans un fichier + `flush()`** : `Rscript` sort en **139**
   (segfault de teardown) et **perd le buffer stdout**.
4. **Détecter le plot sentinelle** (§3.5).
5. **Ne pas dépendre de stdout pour le verdict** — le bilan fait foi.

---

## 7. Phasage

| Phase | Contenu | Dépendance |
|---|---|---|
| **A** | Débloquer CellChat : étiquette `"0"` (décision 1) + déplacer CellChat dans la bibliothèque **projet** (il est aujourd'hui dans la bibliothèque **système** ⇒ casse le garde d'herméticité) | décision 1 |
| **B** | Harnais sur **un** module : spike d'injection + contrat documenté + détecteur de sentinelle + bilan fichier | — |
| **C** | Porter 3–4 scénarios à forte valeur : import → DE → pathways → communication | B |
| **D** | Politique shinytest2/chromote (décision 3) ; greffe MCP (décision 2) | C |

**A est indépendant du harnais** : c'est le correctif d'un défaut de production
déjà identifié.

---

## 8. Décisions en attente

1. **Étiquette `"0"` (CellChat)** —
   (a) échec franc avec message actionnable, ou
   (b) remappage **déclaré** dans l'UI (préfixe `c0, c1…`), tracé en provenance ?
   *Le garde doit vivre dans `R/sc/sc_communication_engine.R` : le freeze test
   interdit toute référence à CellChat dans `sc_communication_input.R`.*
2. **MCP** — étendre `scripts/mcp_server.R` (sans dépendance) **ou** accepter
   `{mcptools}` comme dépendance justifiée ?
3. **`test-shinytest2-*`** — conserver, réduire à un smoke test, ou retirer au
   profit de `testServer` ?

---

## 9. Pendant / ouvert

- **Défaut 2 CellChat** (étiquette `"0"`) — non corrigé, bloque l'usage réel.
- **CellChat hors bibliothèque projet** — casse `check_renv_hermeticity.R`.
- ~~**`'arg' doit être un de "emap", …`** (pathways → Réseaux)~~ — **RÉSOLU le
  2026-09-15, cause établie et MESURÉE** : `choices = c("emap" = .tr(...))`
  inversait nom et valeur, donc `input$network_mode` recevait le libellé traduit
  et `match.arg()` échouait à **tous** les coups — ce n'était **pas** transitoire.
  Corrigé dans les deux modules (`setNames(valeur, libellé)`), gardé par **C13**
  (`tools/check_conventions.R`) et `test-conventions-c13-choices.R`.
- **14 dérives de version** lock ↔ bibliothèque (STATUS §2ar) — non ouvert.
- **`renv::restore()` sur machine propre** — jamais exécuté.

---

## 10. Non-objectifs

- Aucune capture d'écran, aucun navigateur, aucune simulation de clic.
- Aucune nouvelle dépendance sans décision explicite (§8.2).
- Le harnais ne remplace pas la suite unitaire : il la **complète** là où elle
  est aveugle (le câblage réactif).
