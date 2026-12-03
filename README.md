# modreg_shiny

![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)
![R](https://img.shields.io/badge/R-Shiny-276DC3)

Eine Shiny-App für die Lehre zur **moderierten Regression**. Man stellt die Regressionsgewichte $b_0$ bis $b_3$ ein und sieht, wie sich die Regressionsgerade des Prädiktors $X_1$ mit dem Wert des Moderators $X_2$ verändert. Dazu kommen Simple Slopes, ein Johnson-Neyman-Plot und ein Reiter, in dem Prädiktor und Moderator vertauscht sind.

**App:** https://donvollb.github.io/modreg_shiny/

---

## Einstellungen

| Einstellung | Beschreibung |
|---|---|
| $b_0$ bis $b_3$ | Regressionsgewichte des Modells $\hat{Y} = b_0 + b_1 X_1 + b_2 X_2 + b_3 X_1 X_2$ (mit zentrierten UVs) |
| $X_1$ / $X_2$ zentriert | Ohne Haken geht die UV mit einstellbarem Mittelwert ein: $b_0$ bis $b_2$ ändern sich, $b_3$ nicht |
| Stichprobengröße N | Anzahl simulierter Personen |
| Residualvarianz | Streuung der Punkte um die Regressionsfläche |
| SD von $X_1$ und $X_2$ | Standardabweichungen der (zentrierten) UVs |

Die Daten werden so simuliert, dass `lm()` mit zentrierten UVs genau die eingestellten Gewichte ergibt.

## Reiter

| Reiter | Inhalt |
|---|---|
| Regressionsgerade | Bedingte Gerade von $X_1$ für einen wählbaren Wert von $X_2$, mit Gleichung |
| Simple Slopes und Johnson-Neyman | Slopes bei $M \pm 1\,SD$, Johnson-Neyman-Plot, geschätztes Modell mit $\Delta R^2$ |
| Prädiktor und Moderator vertauscht | Dieselbe Gleichung nach $X_2$ umgestellt, Regressionsfläche in 3D |

---

## App lokal ausführen

Die App läuft über [shinylive](https://posit-dev.github.io/r-shinylive/) im Browser, eine Installation ist nicht nötig. Lokal in R:

```r
install.packages(c("shiny", "shinythemes"))
shiny::runApp("app.R")
```

---

## Aufbau des Repositorys

| Datei | Beschreibung |
|---|---|
| `app.R` | Die Shiny-App (einzige Quelle des Codes) |
| `index.qmd` | Webseite mit Erklärung; bindet `app.R` in einen shinylive-Chunk ein |
| `docs/` | Gerenderte Webseite für GitHub Pages |
| `_extensions/` | Quarto-Erweiterung für shinylive |

Um die Webseite nach Änderungen an `app.R` oder `index.qmd` neu zu erstellen, im Ordner des Repositorys `quarto render` ausführen. Dafür werden [Quarto](https://quarto.org/) und das R-Paket `shinylive` benötigt.

---

## Lizenz

Code und Text in diesem Repository stehen unter der MIT-Lizenz, siehe [LICENSE](LICENSE). Der Ordner `docs/index_files/` enthält zusätzlich von shinylive gebündelte Software von Dritten (z. B. webR und R-Pakete), die unter ihren eigenen Lizenzen steht.
