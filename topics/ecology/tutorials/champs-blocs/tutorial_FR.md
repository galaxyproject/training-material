---
layout: tutorial_hands_on

title: Production d'indicateurs champs de bloc
questions:
- Quel est l'état écologique et de la pression de la pêche à pied sur l'habitat « champs de blocs médiolittoraux » ?
- Est-il possible de calculer des indicateurs de biodiversité et de produire des graphes et rapports à partir des données Estamp "champs de bloc" ?
objectives:
- Calcul de l'indice IVR (Visual Rollover Indicator)
- Calcul de l'indice de dissimilarité
- Visualisation de quelques indices de diversité
time_estimation: 1H
key_points:
- Indicateurs de diversité
- Champs de Blocs
contributors:
- Marie59
- yvanlebras
- KontainPluton
lang: fr
translations:
    - en
---


Ce tutoriel vous permettra de mieux appréhender le workflow des indicateurs "champs de blocs". Cela vous aidera à comprendre les effets des changements globaux et locaux sur les habitats marins, et l'efficacité des mesures de gestion adoptées, nécessite un suivi standardisé et des indicateurs robustes et sensibles reflétant l'état des habitats.

L'habitat "champs de blocs médiolittoraux" abrite une grande diversité de micro-habitats et d'espèces en raison de sa forte hétérogénéité structurelle et de sa position intermédiaire sur l'estran, ce qui en fait l'un des habitats médiolittoraux les plus diversifiés et d'un grand intérêt écologique le long de la Manche. -Côte atlantique. C'est aussi un habitat très attractif pour la pêche récréative qui, par le remaniement des blocs, peut impacter les communautés.
Ainsi, l'habitat « champs de blocs médiolittoraux » a fait l'objet de plusieurs initiatives nationales et locales (dont LIFE+ « Expérimentation pour une gestion durable et concertée de la pêche à pied de loisir en France » 2013-2017) pour mieux évaluer son état et le mettre en relation avec la pression de la pêche à pied en vue d'adapter la gestion locale, notamment à travers le réseau des Aires Marines Protégées (Natura 2000, PNM, PNR etc.).

Ces projets ont notamment permis de développer un réseau d'acteurs et de gestionnaires de terrain impliqués et des outils d'évaluation de l'état écologique et de la pression de la pêche à pied :

- le Visual Boulder Turning Indicator (VTI), qui s'apparente à un indicateur « paysage » pour évaluer la pression de pêche sur la base de critères architecturaux ;
- le Boulder Field Ecological Quality Index (BFEQ) - objet de ce rapport - basé sur des variables biotiques et abiotiques qui répondent à la perturbation "blocs retournés".

Ici, nous allons passer en revue les différentes étapes afin d'obtenir ces 2 indicateurs et plus encore.

> <agenda-title>Dans ce tutoriel, nous allons couverir:</agenda-title>
>
> 1. TOC
> {:toc}
>
{: .agenda}

> <details-title>Rapide introduction sur le fonctionnement de Galaxy</details-title>
>
> Vous pouvez quitter le didacticiel et aller vous prélasser sur l'écran principal en cliquant en dehors de l'écran du didacticiel.
> Vous pouvez revenir à tout moment là où vous avez laissé le didacticiel en cliquant sur {% icon level %}.
>
> > <hands-on-title>Se connecter à Galaxy</hands-on-title>
> > 1. Ouvrez votre navigateur internet préféré (Chrome, Safari ou Firefox, s'il vous plaît, pas Edge ;) !!!)
> > 2. Rendez-vous sur votre instance Galaxy
> > 3. Se connecter ou s'enregistrer
> >
> > ![Capture d'écran de l'interface Galaxy avec le bouton d'enregistrement ou de connexion en surbrillance](../../images/champbloc/galaxy_homepage.png "Galaxy homepage")
> >
> > Cette capture d'écran présente l'instance Galaxy Ecology, accessible à l'adresse [usegalaxy.eu](https://ecology.usegalaxy.eu/)
> >
> {: .hands_on}
>
> La page d'acceuil de Galaxy est divisée en 3 parties:
> * Les outils sur la gauche
> * La panneau de visualisation au milieu
> * L'historique des analyses et l'ensemble des fichiers utilisés et générés sur la droite
>
> ![Capture d'écran de l'interface Galaxy, le panneau des outils est à gauche, le panneau principal est au centre et l'historique est à droite.](../../images/champbloc/galaxy_interface.png "Explication de l'interface Galaxy")
>
> La première fois que vous utiliserez Galaxy, il n'y aura aucun fichier dans votre panneau d'historique.
{: .details}

Concentrons-nous maintenant sur notre workflows d'analyse sur l'état écologique de champ de blocs

![workflows d'analyse sur l'état écologique du champ de blocs](../../images/champbloc/workflow_fr.png "Workflow")

# Centraliser les données

{% include _includes/cyoa-choice-fr.html option1="Oui" option2="Non" default="Oui" text="Vos données ESTAMP sont prêtes ?" %}

<div class="Non" markdown="1">

1. Télécharger les données depuis la base ESTAMP accessible sous ce lien [estamp.ofb.fr](https://estamp.ofb.fr/). Dans l'espace « accédez aux données » sur la droite de la page d'accueil ou directement via ce lien [estamp.ofb.fr/donnees](https://estamp.ofb.fr/donnees), vous pourrez accéder au module d'export des données.
2. Pour extraire vos données, appliquez obligatoirement les critères de filtre suivants :
   - **Type de suivi** = `champs de blocs`
   - **Protocole** = `Suivi IVR+QECB national`

   Les autres critères sont optionnels. Vous pouvez les renseigner pour des travaux spécifiques sur des territoires ou des périodes spécifiques au besoin.
3. Lancer la recherche puis l'extraction et vous obtiendrez une archive zip contenant vos fichiers d'intérêt à enregistrer sur votre poste de travail.
4. Dézipper le dossier. Dans le dossier, il y a 7 fichiers .csv qu'il faudra extraire et enregistrer sur votre poste :
   - export.csv
   - fichepecheur.csv
   - bloc_Q1.csv
   - bloc_Q2.csv
   - bloc_Q3.csv
   - bloc_Q4.csv
   - bloc_Q5.csv

   Les outils utilisent **export.csv** et **bloc_Q1.csv** à **bloc_Q5.csv**. Le fichier fichepecheur.csv n'est pas utilisé.

</div>

<div class="Oui" markdown="1">
</div>

> <comment-title>Ancien export ESTAMP</comment-title>
> Les outils acceptent toujours les fichiers de l'ancien export ESTAMP (ficheterrain.csv, champbloc_ivr.csv et champbloc_qecb.csv) : choisissez *ESTAMP V1 files* pour *"Input data format"* dans les formulaires des outils ci-dessous.
{: .comment}

> <hands-on-title>Téléversement des données dans Galaxy</hands-on-title>
> 1. Importer les données dans Galaxy
>
>  * Ouvrir l'outil Galaxy de téléversement de données {% icon galaxy-upload %}
>  * Sélectionner **Choose local files**
>    ![Choisir les fichiers en local](../../images/champbloc/upload.png "téléverser vos données")
>  * Naviguez dans votre ordinateur et récupérez vos fichiers ESTAMP (sélectionnez les six fichiers : export.csv et bloc_Q1.csv à bloc_Q5.csv)
>
>  * Cliquer sur **Start**
>    ![Commencer à charger vos données](../../images/champbloc/start.png "Lancer le chargement des données")
>  * Cliquer sur **Close**
>    ![Fermer la fenêtre de téléversement de données](../../images/champbloc/close.png "Fermer")
>  Vous devez attendre que les données de votre historique s'affichent en couleur verte sur le panneau de droite avant de pouvoir les utiliser.
>    ![Jeux de données prêts à être utilisés](../../images/champbloc/avant_apres.png "Jeux de données prêts")
>
> > <tip-title>Création d'un nouvel historique analytique</tip-title>
> > Créez un nouvel historique pour ce tutoriel et donnez-lui un nom (exemple : "Indicateurs champs de blocs") pour que vous puissiez le retrouver plus tard si besoin.
> >
> > {% snippet faqs/galaxy/histories_create_new.md box_type="none" %}
> >
> {: .tip}
{: .hands_on}

> <details-title>Ce que deviennent les données de l'export ESTAMP</details-title>
>
> Les outils IVR et Dissimilarité convertissent d'abord l'export au format de l'ancien export ESTAMP, puis l'ajoutent à la suite de l'historique ESTAMP intégré aux outils (sorties jusqu'à mars 2023). Les indicateurs couvrent donc toute la série depuis 2014.
>
> - Les sorties de l'export déjà présentes dans l'historique (même site, même date) ne sont pas ajoutées une seconde fois.
> - Les fiches en brouillon sont écartées, sauf si *"Include draft fiches"* est coché.
> - Les sorties sans habitat, les fiches en double pour un même habitat et une même date (la plus complète est gardée) et les blocs dont le numéro ne peut pas être converti sont écartés.
> - La liste de ce qui a été écarté ou réparé se trouve dans la sortie d'erreur du traitement : cliquez sur une sortie, puis sur {% icon details %} *Dataset details*, puis sur *Tool Standard Error*.
> - L'*ID Fiche* attribué aux nouvelles sorties (à partir de 9000001) change à chaque lancement. Le libellé ESTAMP de la fiche est conservé dans la colonne *libellé sortie*.
{: .details}

> <hands-on-title>Lancer toute l'analyse d'un coup</hands-on-title>
>
> Les étapes ci-dessous sont aussi disponibles sous forme de workflow, qui prend les six fichiers et lance les trois outils.
>
> 1. **Importer le workflow** dans Galaxy :
>
>    {% snippet faqs/galaxy/workflows_run_trs.md path="topics/ecology/tutorials/champs-blocs/workflows/main_workflow.ga" title="Champs blocs indicators" %}
>
> 2. Le lancer sur vos six fichiers ESTAMP.
>
{: .hands_on}


# Calcul de l'indicateur visuel de retournement de blocs pour chaque site

Basé sur la proportion de blocs « tournés » et « non tournés », cet indicateur varie de 0 à 5 et peut être rapidement utilisé.

> <tip-title>Comment accéder à l'outil ?</tip-title>
>
> > <hands-on-title>Utilisation d'un outil Galaxy</hands-on-title>
> > 1.  cliquer sur le lien de l'outil {% tool [IVR](toolshed.g2.bx.psu.edu/repos/ecology/cb_ivr/cb_ivr/0.1.0+galaxy0) %} ou taper **ivr** dans le module de recherche du panneau d'outils (en haut à gauche)
> > L'outil sera affiché dans le panneau central Galaxy.
> {: .hands_on}
{: .tip}


## IVR

Rendez-vous sur le formulaire de l'outil **IVR**

> <hands-on-title>Calculer l'indice IVR</hands-on-title>
>
> 1. {% tool [IVR](toolshed.g2.bx.psu.edu/repos/ecology/cb_ivr/cb_ivr/0.1.0+galaxy0) %} avec ces paramètres :
>    - {% icon param-select %} *"Input data format"*: `ESTAMP V2 export (export.csv + bloc_Q1 to bloc_Q5)`
>        - {% icon param-file %} *"ESTAMP V2 export.csv"*: `export.csv`
>        - {% icon param-file %} *"ESTAMP V2 bloc_Q1.csv"* à *"ESTAMP V2 bloc_Q5.csv"*: `bloc_Q1.csv` à `bloc_Q5.csv`
>        - {% icon param-check %} *"Include draft fiches"*: `No`
>        - {% icon param-select %} *"Field separator of the CSV files"*: `Detect from the header line`
>
> 2. Cliquer sur **Run Tool** (cela peut prendre quelques minutes à traiter c'est normal si vous devez attendre un peu surtout si votre connexion internet est faible)
>
> 3. Trois sorties apparaîtront dans votre panneau d'historique à droite.
>
> 4. Visualisation de graphiques
>  * Une fois que les jeux de données sont affichés en vert dans l'historique, cliquer sur **IVR plot**
>  * Puis, cliquer sur l'icone {% icon galaxy-eye %} (oeil) de votre fichier de sortie dans l'historique.
>
>  L'information est affichée dans le panneau du milieu
>
>   ![IVR](../../images/champbloc/ivr.png "IVR for Bilfot"){:width="620px"}
>
> > <tip-title>Rechercher les résultats de votre site</tip-title>
> >
> > 1. En haut du panneau Historique (à droite) allez sur le champ de recherche
> > 2. Tapez le nom de votre site (par exemple "Bilfot")
> > 3. Si rien ne s'affiche, cliquez sur **show hidden** (juste sous le nom de l'historique dans le panneau Historique)
> >
> {: .tip}
> **Pour vos rapports, vous pouvez télécharger ceux que vous souhaitez. Vous ne pourrez pas les visualiser directement sur le panneau central Galaxy car le format docx n'est pas pris en charge !**
>
> 5. Téléchargement des résultats
>
> * Cliquez sur la sortie qui vous intéresse par exemple **Reports**
> * Cliquez sur {% icon galaxy-save %} (télécharger)
{: .hands_on}

# Calcul du coefficient de dissimilarité pour chaque site

## Dissimilarité
Nettoyez vos données, puis calculez le coefficient de dissimilarité.
Utiliser l'outil {% tool [Dissimilarity](toolshed.g2.bx.psu.edu/repos/ecology/cb_dissim/cb_dissim/0.1.0+galaxy0) %}

> <hands-on-title>Calculer des index de dissimilarité</hands-on-title>
>
> 1. {% tool [Dissimilarity](toolshed.g2.bx.psu.edu/repos/ecology/cb_dissim/cb_dissim/0.1.0+galaxy0) %} avec les paramètres suivants :
>    - {% icon param-select %} *"Input data format"*: `ESTAMP V2 export (export.csv + bloc_Q1 to bloc_Q5)`, avec les mêmes fichiers et options que pour l'IVR
>    - {% icon param-select %} *"Quality scale of the plots per site"*: `Reference scale`
>    - {% icon param-text %} *"Last year of the data"*: l'année de votre dernière sortie, par exemple `2026`
>
>    > <comment-title>Échelle de qualité</comment-title>
>    > *Reference scale* utilise les seuils fixes de la série de référence : les couleurs des graphiques gardent le même sens d'un lancement à l'autre. *Computed from the data* recalcule les seuils à partir des quartiles des données fournies : ils changent quand on ajoute des données.
>    {: .comment}
>
> 2. Cliquer sur **Run Tool** (cela peut prendre quelques minutes à traiter c'est normal si vous devez attendre un peu surtout si votre connexion internet est faible)
>
> 3. Visualisation des graphiques
>  * Une fois que les jeux de données sont affichés en vert dans l'historique, choisissez les figures que vous souhaitez visualiser.
>  * Puis, cliquer sur l'icone {% icon galaxy-eye %} (oeil) de votre fichier de sortie dans l'historique.
>
>  Les informations sont affichées dans le panneau central
>
> ![Dissim fs fi](../../images/champbloc/fs_fi.png "dissimilarité des faces sup et inf"){:width="620px"}
>
> ![Dissim bf bm](../../images/champbloc/bf_bm.png "dissimilarité des blocs fixes et mobiles"){:width="620px"}
>
> 4. Téléchargez vos résultats
>
> * Cliquez sur la sortie qui vous intéresse
> * Cliquez sur {% icon galaxy-save %} (télécharger)
>
{: .hands_on}

> <comment-title>Serpules et spirorbes</comment-title>
> L'abondance saisie des serpules et des spirorbes est utilisée ; quand elle est vide, elle est calculée à partir des cinq sous-comptages. Dans le protocole national (ESTAMP V2), ces espèces sont relevées en pourcentage de recouvrement et non en nombre d'individus : elles pèsent donc moins dans la dissimilarité des sorties réalisées depuis 2023.
{: .comment}

## Indicateurs de diversité
À partir des données nettoyées par l'étape de dissimilarité, calculez des indicateurs de diversité.
Utiliser l'outil {% tool [Diversity indicators](toolshed.g2.bx.psu.edu/repos/ecology/cb_div/cb_div/0.1.0+galaxy0) %}

> <hands-on-title>Calculer des indicateurs de diversité</hands-on-title>
>
> 1. {% tool [Diversity indicators](toolshed.g2.bx.psu.edu/repos/ecology/cb_div/cb_div/0.1.0+galaxy0) %} avec les paramètres suivants :
>    - {% icon param-file %} *"Input clean data"*: `input` (Clean Rdata)
>
> 2. Cliquer sur **Run Tool**
>
> 3. Visualisation des graphiques
>  * Une fois que les jeux de données sont affichés en vert dans l'historique, choisissez les figures que vous souhaitez visualiser.
>  * Puis, cliquer sur l'icone {% icon galaxy-eye %} (oeil) de votre fichier de sortie dans l'historique.
>
> ![Div ](../../images/champbloc/simpson.jpg "Indicateur de Simpson"){:width="620px"}
>
> 4. Téléchargez vos résultats
>
> * Cliquez sur la sortie qui vous intéresse
> * Cliquez sur {% icon galaxy-save %} (télécharger)
>
{: .hands_on}

# Conclusion
Voilà, vous avez terminé votre étude sur l'état de la biodiversité de vos champs blocs.
