# Simulation eulerienne semi-lagrangienne

Maquette pedagogique HTML/CSS/JavaScript pour visualiser un ecoulement 2D
autour d'un obstacle cylindrique.

Le code illustre une approche eulerienne qualitative avec :

- advection semi-lagrangienne ;
- correction locale de divergence inspiree de la methode de Matthias Muller ;
- obstacle cylindrique fixe ;
- visualisation de la fumee, de la vitesse, de la pression, de la divergence et
  de la vorticite ;
- estimation pedagogique de forces de pression regroupees en quatre secteurs
  `NE`, `NW`, `SE`, `SW`.

## Utilisation

Ouvrir simplement `index.html` dans un navigateur recent.

La simulation est autonome et ne depend d'aucune bibliotheque externe.

## Limites

Cette page est une maquette didactique. Les champs et les forces affichees
servent a expliquer les idees numeriques et physiques ; ils ne constituent pas
une validation CFD quantitative.
