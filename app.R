# Moderierte Regression
# Shiny-App für die Lehre: Wie verändert der Moderator die Regressionsgerade
# des Prädiktors? Simple Slopes, Johnson-Neyman-Plot, Zentrierung und die
# Symmetrie von Prädiktor und Moderator.
#
# Lokal starten: shiny::runApp("app.R")
# Benötigte Pakete: shiny, shinythemes

library(shiny)
library(shinythemes)

# ---- Feste Werte --------------------------------------------------------------

MAX_N <- 1000

# Rollenfarben wie in den Folien (b0 navy, b1 teal, b2 orange, b3 violett)
FARBEN_B <- c("#042C58", "#006B6B", "#B35900", "#4C3575")

# Divergierende Farben für den Moderator: niedrig (blau) – mittel (grau) – hoch (rot)
FARBE_NIEDRIG <- "#1f5fa8"
FARBE_MITTEL <- "#808080"
FARBE_HOCH <- "#b2182b"
FARBE_SIGNIFIKANT <- "#e6e6e6"

# ---- Zahlen -------------------------------------------------------------------

zahl <- function(x, d = 2) {
  # + 0 macht aus −0 eine 0, damit nicht "−0.00" erscheint
  sub("^-", "−", formatC(round(x, d) + 0, format = "f", digits = d))
}

p_wert <- function(p) {
  ifelse(p < .001, "< .001", sub("^0", "", formatC(p, format = "f", digits = 3)))
}

# ---- Formeln in Mathe-Schrift (MathML, ohne zusätzliche Bibliothek) -----------

mi <- function(x) paste0("<mi>", x, "</mi>")
mn <- function(x) paste0("<mn>", x, "</mn>")
mo <- function(x) paste0("<mo>", x, "</mo>")
msub <- function(basis, index) paste0("<msub>", basis, index, "</msub>")
mathe <- function(...) paste0('<math display="inline">', paste0(...), "</math>")
mfarbe <- function(inhalt, farbe) {
  paste0('<mrow style="color:', farbe, ';font-weight:bold">', inhalt, "</mrow>")
}

M_MAL <- mo("⋅")
M_YDACH <- '<mover accent="true"><mi>Y</mi><mo>^</mo></mover>'
m_x <- function(var) msub(mi("X"), mn(substr(var, 2, 2))) # "x1" -> X₁
m_b <- function(i) msub(mi("b"), mn(i))
m_bf <- function(i) mfarbe(m_b(i), FARBEN_B[i + 1]) # farbiges b
m_zahl <- function(x, klammer = FALSE) {
  if (klammer && round(x, 2) < 0) paste0(mo("("), mn(zahl(x)), mo(")")) else mn(zahl(x))
}

# Kurzformen für Fließtext
X <- list(x1 = mathe(m_x("x1")), x2 = mathe(m_x("x2")))
B <- sapply(0:3, function(i) mathe(m_b(i)))
BF <- sapply(0:3, function(i) mathe(m_bf(i)))
Y <- mathe(mi("Y"))
YDACH <- mathe(M_YDACH)
gleich <- function(var, wert, d = 2) mathe(m_x(var), mo("="), mn(zahl(wert, d)))

# ---- Hilfsfunktionen ----------------------------------------------------------

anderer <- function(var) if (var == "x1") "x2" else "x1"

# Symbol für Grafiken (plotmath): X[1] kursiv
p_x <- function(var) if (var == "x1") quote(italic(X)[1]) else quote(italic(X)[2])

# Variablenname wie im R-Skript der Sitzung: X1.c (zentriert) oder X1
r_name <- function(var, zentriert) paste0(toupper(var), if (zentriert) ".c")

# Farbe eines Moderatorwerts, z = Abstand vom Mittelwert in SD (±1.5 SD = volle Farbe)
moderator_farbe <- function(z, mitte = FARBE_MITTEL, alpha = 1) {
  rampe <- colorRamp(c(FARBE_NIEDRIG, mitte, FARBE_HOCH))
  z <- (pmin(pmax(z, -1.5), 1.5) + 1.5) / 3
  rgb(rampe(z) / 255, alpha = alpha)
}

# Text mit halbtransparentem weißem Hintergrund (pos = 2: links, 4: rechts),
# dy: vertikaler Versatz in Zeilenhöhen
beschriftung <- function(x, y, label, pos, cex = 0.95, dy = 0) {
  abstand <- strwidth("m", cex = cex) * 0.6
  breite <- strwidth(label, cex = cex)
  hoehe <- strheight(label, cex = cex)
  y <- y + dy * hoehe
  x0 <- if (pos == 4) x + abstand else x - abstand - breite
  rect(x0 - abstand * 0.4, y - hoehe * 0.9, x0 + breite + abstand * 0.4, y + hoehe * 0.9,
       col = rgb(1, 1, 1, 0.85), border = NA)
  text(x0, y, label, adj = c(0, 0.5), col = "grey15", cex = cex)
}

# ---- Daten simulieren ---------------------------------------------------------

# Die Daten werden so erzeugt, dass lm(y ~ x1 * x2) mit zentrierten UVs genau die
# eingestellten Koeffizienten und die eingestellte Residualvarianz ergibt. Die UVs
# haben genau M = 0, die eingestellte SD und sind unkorreliert.
# Alle Zufallszahlen werden für MAX_N gezogen und dann zugeschnitten: Bei gleicher
# Stichprobennummer bleiben die Daten gleich, wenn nur Einstellungen geändert werden.
simuliere_daten <- function(n, b, sd_x1, sd_x2, var_e, seed) {
  set.seed(seed)
  z1 <- rnorm(MAX_N)[seq_len(n)]
  z2 <- rnorm(MAX_N)[seq_len(n)]
  e <- rnorm(MAX_N)[seq_len(n)]

  z1 <- as.vector(scale(z1))
  z2 <- as.vector(scale(residuals(lm(z2 ~ z1))))
  x1 <- sd_x1 * z1
  x2 <- sd_x2 * z2

  X <- cbind(1, x1, x2, x1 * x2)
  e <- lm.fit(X, e)$residuals
  e <- e * sqrt(var_e * (n - 4) / sum(e^2))

  data.frame(x1 = x1, x2 = x2, y = as.vector(X %*% b) + e)
}

# Unzentrierte UVs: dieselben Personen, nur der Mittelwert wird addiert
analysedaten <- function(daten, zentriert, mittelwerte) {
  for (var in c("x1", "x2")) {
    if (!zentriert[[var]]) daten[[var]] <- daten[[var]] + mittelwerte[[var]]
  }
  daten
}

# ---- Bedingte Effekte ---------------------------------------------------------

# Bedingter Intercept und Slope von `pred`, wenn der andere UV den Wert `w` hat
bedingte_effekte <- function(modell, pred, w) {
  mod <- anderer(pred)
  b <- coef(modell)
  V <- vcov(modell)
  ia <- "x1:x2"
  q <- qt(.975, df.residual(modell))

  slope <- b[[pred]] + b[[ia]] * w
  se <- sqrt(V[pred, pred] + 2 * w * V[pred, ia] + w^2 * V[ia, ia])
  t <- slope / se
  data.frame(
    wert = w,
    intercept = b[["(Intercept)"]] + b[[mod]] * w,
    slope = slope,
    se = se,
    t = t,
    p = 2 * pt(-abs(t), df.residual(modell)),
    lo = slope - q * se,
    hi = slope + q * se
  )
}

# Johnson-Neyman: Werte des Moderators, an denen der Slope von `pred` genau
# p = .05 hat. Lösung von (b1 + b3·w)² = t²krit · Var(b1 + b3·w)
johnson_neyman <- function(modell, pred = "x1") {
  b <- coef(modell)
  V <- vcov(modell)
  ia <- "x1:x2"
  q2 <- qt(.975, df.residual(modell))^2

  A <- b[[ia]]^2 - q2 * V[ia, ia]
  B <- 2 * (b[[pred]] * b[[ia]] - q2 * V[pred, ia])
  C <- b[[pred]]^2 - q2 * V[pred, pred]
  disk <- B^2 - 4 * A * C

  grenzen <- if (disk > 0 && abs(A) > 1e-12) sort((-B + c(-1, 1) * sqrt(disk)) / (2 * A)) else numeric(0)
  list(
    grenzen = grenzen,
    # A > 0: signifikant außerhalb der Grenzen, A < 0: innerhalb
    aussen_signifikant = A > 0,
    immer_signifikant = length(grenzen) == 0 && C > 0
  )
}

# ---- Grafiken -----------------------------------------------------------------

# Reiter 1 und 3: Gerade von `pred` bei einem festen Wert des anderen UV
zeichne_gerade <- function(daten, modell, pred, wert, zentriert) {
  mod <- anderer(pred)
  x <- daten[[pred]]
  m <- daten[[mod]]
  m_mitte <- mean(m)
  sd_m <- sd(m)
  be <- bedingte_effekte(modell, pred, wert)
  be0 <- bedingte_effekte(modell, pred, 0)

  # Personen mit einem Moderatorwert nahe am eingestellten Wert kräftig zeigen
  naehe <- exp(-0.5 * ((m - wert) / (0.3 * sd_m))^2)
  farben <- moderator_farbe((m - m_mitte) / sd_m, mitte = "#b8b8b8", alpha = 0.15 + 0.85 * naehe)
  reihenfolge <- order(naehe)
  linienfarbe <- moderator_farbe((wert - m_mitte) / sd_m, mitte = "#505050")

  # x-Achse immer mit 0 (dort liegt der Intercept). y-Achse fest über den ganzen
  # Reglerbereich, damit die Grafik beim Verschieben nicht springt.
  xlim <- range(c(x, 0))
  ende <- bedingte_effekte(modell, pred, m_mitte + c(-3, 3) * sd_m)$intercept
  ylim <- range(c(daten$y, ende))

  rolle <- if (pred == "x1") "Prädiktor" else "jetzt Prädiktor"
  skala <- if (zentriert[[pred]]) "zentriert" else "unzentriert"

  op <- par(mar = c(4.5, 4.5, 3, 1), las = 1, cex = 1.1)
  on.exit(par(op))
  plot(
    x[reihenfolge], daten$y[reihenfolge],
    pch = 16, cex = 1.05, col = farben[reihenfolge],
    xlim = xlim, ylim = ylim,
    xlab = bquote(.(p_x(pred)) ~ "(" * .(rolle) * "," ~ .(skala) * ")"),
    ylab = expression(italic(Y) ~ "(Kriterium)"),
    main = bquote("Gerade für" ~ .(p_x(pred)) ~ "bei" ~ .(p_x(mod)) == .(zahl(wert))),
    font.main = 1, cex.main = 1.15
  )
  abline(v = 0, col = "grey75", lty = 3)

  # Zum Vergleich: Gerade bei Moderator = 0 (Slope = b1 bzw. b2)
  if (abs(wert) > 1e-8) {
    abline(a = be0$intercept, b = be0$slope, col = "grey45", lwd = 2, lty = 2)
  }

  # Bedingte Gerade
  abline(a = be$intercept, b = be$slope, col = "white", lwd = 7)
  abline(a = be$intercept, b = be$slope, col = linienfarbe, lwd = 4)

  # Steigungsdreieck (eine Einheit nach rechts) und bedingter Intercept
  segments(0, be$intercept, 1, be$intercept, col = FARBEN_B[2], lwd = 2, lty = 2)
  if (abs(be$slope) > 1e-6) {
    arrows(1, be$intercept, 1, be$intercept + be$slope,
           col = FARBEN_B[2], lwd = 2.5, length = 0.08)
  }
  beschriftung(1, be$intercept + be$slope / 2, paste("Slope =", zahl(be$slope)), pos = 4)
  points(0, be$intercept, pch = 21, bg = FARBEN_B[1], col = "white", cex = 2, lwd = 1.5)
  # Text links vom Intercept; liegt 0 am linken Rand (unzentriert), rechts davon.
  # Über bzw. unter der Geraden, damit er sie nicht verdeckt.
  label <- paste("Intercept =", zahl(be$intercept))
  links <- (0 - par("usr")[1]) > 1.3 * strwidth(label, cex = 0.95)
  oben <- if (links) be$slope >= 0 else be$slope < 0
  beschriftung(0, be$intercept, label, pos = if (links) 2 else 4,
               dy = if (oben) 1.3 else -1.3)

  null_text <- if (zentriert[[mod]]) "(Mittelwert)" else "(nicht der Mittelwert)"
  legend(
    "topleft",
    legend = c(
      as.expression(bquote("Gerade bei" ~ .(p_x(mod)) == .(zahl(wert)))),
      as.expression(bquote("Gerade bei" ~ .(p_x(mod)) == 0 ~ .(null_text))),
      as.expression(bquote(.(p_x(mod)) ~ "niedrig")),
      as.expression(bquote(.(p_x(mod)) ~ "hoch"))
    ),
    col = c(linienfarbe, "grey45", FARBE_NIEDRIG, FARBE_HOCH),
    lty = c(1, 2, NA, NA), lwd = c(4, 2, NA, NA), pch = c(NA, NA, 16, 16),
    bg = rgb(1, 1, 1, 0.85), box.col = "grey85", cex = 0.85
  )
}

# Reiter 2: Simple Slopes bei M − 1 SD, M und M + 1 SD des Moderators
zeichne_simple_slopes <- function(daten, modell) {
  x <- daten$x1
  m_mitte <- mean(daten$x2)
  sd_m <- sd(daten$x2)
  werte <- m_mitte + c(-1, 0, 1) * sd_m
  farben <- c(FARBE_NIEDRIG, FARBE_MITTEL, FARBE_HOCH)
  linien <- c(2, 1, 4)
  namen <- c("M − 1 SD", "M", "M + 1 SD")
  b <- coef(modell)
  V <- vcov(modell)
  q <- qt(.975, df.residual(modell))
  raster <- seq(min(x), max(x), length.out = 100)

  op <- par(mar = c(4.5, 4.5, 3, 7.5), las = 1, cex = 1.1)
  on.exit(par(op))
  plot(
    x, daten$y,
    pch = 16, cex = 0.9,
    col = moderator_farbe((daten$x2 - m_mitte) / sd_m, mitte = "#b8b8b8", alpha = 0.3),
    xlab = expression(italic(X)[1] ~ "(Prädiktor)"),
    ylab = expression(italic(Y) ~ "(Kriterium)"),
    main = expression("Simple Slopes von" ~ italic(X)[1] ~ "bei niedrigem, mittlerem und hohem" ~ italic(X)[2]),
    font.main = 1, cex.main = 1.05
  )

  for (k in seq_along(werte)) {
    w <- werte[k]
    X <- cbind(1, raster, w, raster * w)
    fit <- as.vector(X %*% b)
    se <- sqrt(rowSums((X %*% V) * X))
    polygon(c(raster, rev(raster)), c(fit - q * se, rev(fit + q * se)),
            col = adjustcolor(farben[k], 0.15), border = NA)
    lines(raster, fit, col = "white", lwd = 5.5)
    lines(raster, fit, col = farben[k], lwd = 3, lty = linien[k])
    text(max(raster), fit[length(fit)], namen[k], pos = 4, xpd = TRUE,
         col = "grey15", cex = 0.9)
  }
  legend(
    "topleft",
    title = expression("Moderator" ~ italic(X)[2]),
    legend = paste0(namen, " (", sapply(werte, zahl), ")"),
    col = farben, lty = linien, lwd = 3,
    bg = rgb(1, 1, 1, 0.85), box.col = "grey85", cex = 0.85
  )
}

# Reiter 2: Johnson-Neyman-Plot
zeichne_jn <- function(daten, modell) {
  x2 <- daten$x2
  sd_m <- sd(x2)
  xlim <- range(x2) + c(-0.05, 0.05) * diff(range(x2))
  raster <- seq(xlim[1], xlim[2], length.out = 500)
  be <- bedingte_effekte(modell, "x1", raster)
  jn <- johnson_neyman(modell, "x1")
  ylim <- range(be$lo, be$hi, 0)

  op <- par(mar = c(4.5, 4.5, 3, 1), las = 1, cex = 1.1)
  on.exit(par(op))
  plot(
    raster, be$slope, type = "n",
    xlim = xlim, ylim = ylim, xaxs = "i",
    xlab = expression("Moderator" ~ italic(X)[2]),
    ylab = expression("Slope von" ~ italic(X)[1]),
    main = "Johnson-Neyman-Plot",
    font.main = 1, cex.main = 1.15
  )

  # Bereiche mit p < .05 hinterlegen
  usr <- par("usr")
  laeufe <- rle(be$p < .05)
  ende <- cumsum(laeufe$lengths)
  start <- ende - laeufe$lengths + 1
  for (k in which(laeufe$values)) {
    rect(raster[start[k]], usr[3], raster[ende[k]], usr[4],
         col = FARBE_SIGNIFIKANT, border = NA)
  }
  box()

  abline(h = 0, col = "grey40")
  polygon(c(raster, rev(raster)), c(be$lo, rev(be$hi)),
          col = adjustcolor(FARBEN_B[2], 0.25), border = NA)
  lines(raster, be$slope, col = FARBEN_B[2], lwd = 3)
  abline(v = jn$grenzen, col = "grey25", lty = 2, lwd = 1.5)
  rug(x2, col = "grey40")

  # Simple Slopes als Punkte
  ss <- bedingte_effekte(modell, "x1", mean(x2) + c(-1, 0, 1) * sd_m)
  points(ss$wert, ss$slope, pch = 21, cex = 1.8, lwd = 1.5, col = "white",
         bg = c(FARBE_NIEDRIG, FARBE_MITTEL, FARBE_HOCH))

  legend(
    "topleft",
    legend = c(expression("Slope von" ~ italic(X)[1]), "95%-Konfidenzintervall",
               "Slope signifikant (p < .05)", "Simple Slopes (M ± 1 SD)"),
    col = c(FARBEN_B[2], adjustcolor(FARBEN_B[2], 0.25), FARBE_SIGNIFIKANT, "grey30"),
    lwd = c(3, NA, NA, NA), pch = c(NA, 15, 15, 21), pt.cex = c(1, 2.2, 2.2, 1.4),
    pt.bg = c(NA, NA, NA, FARBE_MITTEL),
    bg = rgb(1, 1, 1, 0.85), box.col = "grey85", cex = 0.85
  )
}

# Reiter 3: Regressionsfläche mit beiden bedingten Geraden
zeichne_flaeche <- function(daten, modell, wert_x2, wert_x1, drehung) {
  b <- unname(coef(modell))
  g1 <- mean(daten$x1) + seq(-3, 3, length.out = 25) * sd(daten$x1)
  g2 <- mean(daten$x2) + seq(-3, 3, length.out = 25) * sd(daten$x2)
  f <- function(a, c) b[1] + b[2] * a + b[3] * c + b[4] * a * c
  z <- outer(g1, g2, f)

  op <- par(mar = c(1, 1, 2, 1), cex = 1.05)
  on.exit(par(op))
  pm <- persp(
    g1, g2, z,
    theta = drehung, phi = 25, expand = 0.75,
    col = "grey96", border = "grey72",
    xlab = "X1 (Prädiktor)", ylab = "X2 (Moderator)", zlab = "Y",
    ticktype = "detailed", nticks = 5, cex.axis = 0.8
  )
  lines(trans3d(g1, wert_x2, f(g1, wert_x2), pm), col = "grey10", lwd = 4)
  lines(trans3d(wert_x1, g2, f(wert_x1, g2), pm), col = "grey10", lwd = 4, lty = 2)
  legend(
    "topleft",
    legend = c(
      as.expression(bquote("Gerade für" ~ italic(X)[1] ~ "bei" ~ italic(X)[2] == .(zahl(wert_x2)) ~ "(Reiter 1)")),
      as.expression(bquote("Gerade für" ~ italic(X)[2] ~ "bei" ~ italic(X)[1] == .(zahl(wert_x1)) ~ "(oben)"))
    ),
    lty = c(1, 2), lwd = 4, col = "grey10",
    bg = rgb(1, 1, 1, 0.85), box.col = "grey85", cex = 0.85
  )
}

# ---- Gleichung und Text -------------------------------------------------------

gleichung <- function(modell, pred, wert, zentriert, mittelwerte) {
  b <- unname(coef(modell))
  mod <- anderer(pred)
  be <- bedingte_effekte(modell, pred, wert)
  xp <- m_x(pred)
  xm <- m_x(mod)
  # Index des Gewichts für den Prädiktor und den Moderator (0-basiert wie b0..b3)
  ip <- if (pred == "x1") 1 else 2
  im <- if (pred == "x1") 2 else 1
  zf <- function(i, klammer = TRUE) mfarbe(m_zahl(b[i + 1], klammer && i > 0), FARBEN_B[i + 1])

  modellzeile <- mathe(
    M_YDACH, mo("="), m_bf(0), mo("+"), m_bf(1), M_MAL, m_x("x1"), mo("+"),
    m_bf(2), M_MAL, m_x("x2"), mo("+"), m_bf(3), M_MAL, m_x("x1"), M_MAL, m_x("x2")
  )
  umgestellt <- mathe(
    M_YDACH, mo("="), mo("("), m_bf(0), mo("+"), m_bf(im), M_MAL, xm, mo(")"), mo("+"),
    mo("("), m_bf(ip), mo("+"), m_bf(3), M_MAL, xm, mo(")"), M_MAL, xp
  )
  eingesetzt <- mathe(
    M_YDACH, mo("="), mo("("), zf(0), mo("+"), zf(im), M_MAL, m_zahl(wert, TRUE), mo(")"),
    mo("+"), mo("("), zf(ip), mo("+"), zf(3), M_MAL, m_zahl(wert, TRUE), mo(")"), M_MAL, xp
  )
  ergebnis <- mathe(
    M_YDACH, mo("="), mn(zahl(be$intercept)),
    mo(if (round(be$slope, 2) < 0) "−" else "+"), mn(zahl(abs(be$slope))), M_MAL, xp
  )

  zeile <- function(label, inhalt) {
    paste0("<tr><td class='gl-label'>", label, "</td><td>", inhalt, "</td></tr>")
  }
  tabelle <- paste0(
    "<table class='gleichung'>",
    zeile("Modell", modellzeile),
    zeile(paste("Umgestellt nach", X[[pred]]), umgestellt),
    zeile(paste(gleich(mod, wert), "eingesetzt"), eingesetzt),
    zeile("", ergebnis),
    "</table>"
  )

  # Interpretation
  b3 <- b[4]
  veraenderung <- if (round(be$slope, 2) == 0) {
    paste("bleibt", YDACH, "(fast) gleich")
  } else {
    paste(if (be$slope > 0) "steigt" else "sinkt", YDACH, "um", zahl(abs(be$slope)))
  }
  saetze <- paste0(
    "Bei ", gleich(mod, wert), " ist der bedingte Slope von ", X[[pred]], " ",
    zahl(be$slope), ": Steigt ", X[[pred]], " um eine Einheit, ", veraenderung, "."
  )
  if (abs(wert) < 1e-8) {
    saetze <- paste0(saetze, " Bei ", gleich(mod, 0, 0), " entspricht der Slope genau ", BF[ip + 1], ".")
  }
  saetze <- paste(saetze, if (abs(b3) < 1e-8) {
    paste0("Mit ", BF[4], " = 0 gibt es keine Interaktion: Der Slope von ", X[[pred]],
           " ist für alle Werte von ", X[[mod]], " gleich.")
  } else {
    paste0(
      "Steigt ", X[[mod]], " um eine Einheit, wird der Slope von ", X[[pred]], " um ",
      BF[4], " = ", zahl(abs(b3)), " ", if (b3 > 0) "größer" else "kleiner", "."
    )
  })
  if (!zentriert[[mod]]) {
    saetze <- paste0(
      saetze, "<br><i>", X[[mod]], " ist nicht zentriert: ", gleich(mod, 0, 0),
      " ist deshalb nicht der Mittelwert (M = ", zahl(mittelwerte[[mod]]), "). ", BF[ip + 1],
      ", der Slope von ", X[[pred]], " bei ", gleich(mod, 0, 0), ", beschreibt also nicht",
      " den Zusammenhang bei durchschnittlichem ", X[[mod]], ".</i>"
    )
  }
  HTML(paste0(tabelle, "<p>", saetze, "</p>"))
}

simple_slopes_tabelle <- function(daten, modell) {
  werte <- mean(daten$x2) + c(-1, 0, 1) * sd(daten$x2)
  ss <- bedingte_effekte(modell, "x1", werte)
  data.frame(
    "Moderator X2" = c("M − 1 SD", "M", "M + 1 SD"),
    "Wert von X2" = zahl(ss$wert),
    "Intercept" = zahl(ss$intercept),
    "Slope von X1" = zahl(ss$slope, 3),
    "SE" = zahl(ss$se, 3),
    "t" = zahl(ss$t),
    "p" = p_wert(ss$p),
    "95%-KI" = paste0("[", zahl(ss$lo, 3), ", ", zahl(ss$hi, 3), "]"),
    check.names = FALSE
  )
}

jn_text <- function(daten, modell) {
  jn <- johnson_neyman(modell, "x1")
  bereich <- range(daten$x2)
  hm <- X$x2
  hp <- X$x1

  if (length(jn$grenzen) == 0) {
    text <- if (jn$immer_signifikant) {
      paste0("Der Slope von ", hp, " ist für alle Werte von ", hm, " signifikant (p < .05).")
    } else {
      paste0("Der Slope von ", hp, " ist für keinen Wert von ", hm, " signifikant (p < .05).")
    }
  } else {
    g <- jn$grenzen
    text <- if (jn$aussen_signifikant) {
      paste0(
        "Der Slope von ", hp, " ist signifikant (p < .05), wenn ", hm,
        " kleiner als ", zahl(g[1]), " oder größer als ", zahl(g[2]),
        " ist. Dazwischen ist er nicht signifikant."
      )
    } else {
      paste0(
        "Der Slope von ", hp, " ist nur signifikant (p < .05), wenn ", hm,
        " zwischen ", zahl(g[1]), " und ", zahl(g[2]), " liegt."
      )
    }
    ausserhalb <- g < bereich[1] | g > bereich[2]
    if (any(ausserhalb)) {
      text <- paste0(
        text, " <i>Hinweis: ",
        if (all(ausserhalb)) "Beide Grenzen liegen" else "Eine Grenze liegt",
        " außerhalb der beobachteten Werte von ", hm,
        ". Dort sollte man nicht interpretieren.</i>"
      )
    }
  }
  HTML(paste0(
    "<p>", text, "<br>Beobachtete Werte von ", hm, ": ", zahl(bereich[1]),
    " bis ", zahl(bereich[2]), " (Striche an der x-Achse).</p>"
  ))
}

modell_tabelle <- function(modell, zentriert) {
  s <- coef(summary(modell))
  n1 <- r_name("x1", zentriert$x1)
  n2 <- r_name("x2", zentriert$x2)
  data.frame(
    "Gewicht" = c("b0", "b1", "b2", "b3"),
    "Term in R" = c("(Intercept)", n1, n2, paste0(n1, ":", n2)),
    "b" = zahl(s[, 1], 3),
    "SE" = zahl(s[, 2], 3),
    "t" = zahl(s[, 3]),
    "p" = p_wert(s[, 4]),
    check.names = FALSE
  )
}

modell_formel <- function(zentriert) {
  paste0(
    "<p><code>lm(Y ~ ", r_name("x1", zentriert$x1), " * ",
    r_name("x2", zentriert$x2), ")</code></p>"
  )
}

modellguete_text <- function(daten, modell) {
  ohne <- lm(y ~ x1 + x2, data = daten)
  r2 <- summary(modell)$r.squared
  r2_ohne <- summary(ohne)$r.squared
  vergleich <- anova(ohne, modell)
  r2_text <- function(x) sub("^0", "", formatC(x, format = "f", digits = 3))
  HTML(paste0(
    "<p><i>R</i>² = ", r2_text(r2), "; Inkrement durch die Interaktion: ",
    "Δ<i>R</i>² = ", r2_text(r2 - r2_ohne), ", <i>F</i>(1, ", vergleich$Res.Df[2], ") = ",
    zahl(vergleich$F[2]), ", <i>p</i> ", sub("^([^<])", "= \\1", p_wert(vergleich$`Pr(>F)`[2])),
    ".</p>"
  ))
}

# ---- UI -----------------------------------------------------------------------

# Text aus Teilen zusammensetzen, ohne Leerzeichen vor Satzzeichen ("X₂ ." -> "X₂.")
# und ohne Zeilenumbruch zwischen Formel und folgendem Satzzeichen
satz <- function(...) {
  text <- gsub(" ([.,;:])", "\\1", paste(...))
  HTML(gsub("(<math[^>]*>(?:(?!</math>).)*</math>[.,;:])",
            "<span style='white-space:nowrap'>\\1</span>", text, perl = TRUE))
}
hinweis <- function(...) div(class = "input-hinweis", satz(...))

koeff_slider <- function(id, label, value, min = -1, max = 1) {
  sliderInput(id, HTML(label), min = min, max = max, value = value, step = 0.05)
}

wert_steuerung <- function(id, label) {
  tagList(
    sliderInput(
      id, HTML(label),
      min = -3, max = 3, value = 0, step = 0.05, width = "100%",
      animate = animationOptions(interval = 250, loop = TRUE)
    ),
    div(
      class = "wert-knoepfe",
      actionButton(paste0(id, "_niedrig"), "M − 1 SD", class = "btn-sm"),
      actionButton(paste0(id, "_mittel"), "M", class = "btn-sm"),
      actionButton(paste0(id, "_hoch"), "M + 1 SD", class = "btn-sm")
    )
  )
}

ui <- fluidPage(
  theme = shinytheme("cerulean"),
  tags$head(tags$style(HTML("
    math { font-size: 1.1em; }
    table.gleichung { margin: 0.5em 0 1em 0; }
    table.gleichung math { font-size: 1.3em; }
    table.gleichung td { padding: 0.3em 0.8em 0.3em 0; vertical-align: middle; }
    td.gl-label { color: #666; font-size: 0.9em; white-space: nowrap; }
    .input-hinweis { font-size: 0.85em; color: #666; margin: -8px 0 16px 0; }
    .input-hinweis math { font-size: 1.05em; }
    .wert-knoepfe { margin: -0.5em 0 1em 0; }
    .wert-knoepfe .btn { margin-right: 0.3em; }
  "))),
  titlePanel("Moderierte Regression"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Regressionsgewichte"),
      hinweis("Die Regler legen das Modell mit zentrierten UVs fest."),
      koeff_slider("b0", paste0(B[1], ": Intercept"), 1, min = -3, max = 3),
      hinweis("Erwartetes", Y, "bei durchschnittlichem", X$x1, "und", X$x2, "."),
      koeff_slider("b1", paste0(B[2], ": Prädiktor ", X$x1), 0.4),
      hinweis("Slope von", X$x1, "bei durchschnittlichem", X$x2, "."),
      koeff_slider("b2", paste0(B[3], ": Moderator ", X$x2), 0.2),
      hinweis("Slope von", X$x2, "bei durchschnittlichem", X$x1, "."),
      koeff_slider("b3", paste0(B[4], ": Interaktion ", X$x1, " · ", X$x2), 0.3),
      hinweis("Um so viel ändert sich der Slope von", X$x1, ", wenn", X$x2,
              "um eine Einheit steigt (und umgekehrt)."),

      h4("Zentrierung"),
      checkboxInput("zentriert_x1", HTML(paste(X$x1, "zentriert")), value = TRUE),
      hinweis(B[3], "ist immer der Slope von", X$x2, "bei", gleich("x1", 0, 0), ". Zentriert ist",
              "das der Mittelwert von", X$x1, ", unzentriert oft ein Wert, der gar nicht vorkommt."),
      conditionalPanel(
        "!input.zentriert_x1",
        sliderInput("m_x1", HTML(paste("Mittelwert von", X$x1)), min = 0, max = 5, value = 3, step = 0.1),
        hinweis("Zum Beispiel 3 bei einer Skala von 1 bis 5.")
      ),
      checkboxInput("zentriert_x2", HTML(paste(X$x2, "zentriert")), value = TRUE),
      hinweis(B[2], "ist immer der Slope von", X$x1, "bei", gleich("x2", 0, 0), ". Zentriert ist",
              "das der Mittelwert von", X$x2, ", unzentriert oft ein Wert, der gar nicht vorkommt."),
      conditionalPanel(
        "!input.zentriert_x2",
        sliderInput("m_x2", HTML(paste("Mittelwert von", X$x2)), min = 0, max = 5, value = 3, step = 0.1),
        hinweis("Zum Beispiel 3 bei einer Skala von 1 bis 5.")
      ),
      hinweis(
        "Es sind immer dieselben Personen. Ohne Zentrierung ändern sich",
        B[1], ",", B[2], "und", B[3], ";", B[4], ", <i>R</i>², die Geraden und die",
        "Simple Slopes bleiben gleich."
      ),

      h4("Stichprobe"),
      sliderInput("n", "Stichprobengröße N", min = 20, max = MAX_N, value = 200, step = 10),
      hinweis("Mehr Personen: kleinere Standardfehler, schmalere Konfidenzintervalle."),
      sliderInput("var_e", "Residualvarianz", min = 0.1, max = 4, value = 1, step = 0.1),
      hinweis("Wie stark die Punkte um die Regressionsfläche streuen. Mehr Streuung: kleineres",
              "<i>R</i>², größere Standardfehler."),
      sliderInput("sd_x1", HTML(paste("SD von", X$x1)), min = 0.5, max = 2, value = 1, step = 0.1),
      hinweis("Streuung des Prädiktors."),
      sliderInput("sd_x2", HTML(paste("SD von", X$x2)), min = 0.5, max = 2, value = 1, step = 0.1),
      hinweis("Streuung des Moderators. Bestimmt, wo M ± 1 SD für die Simple Slopes liegen."),
      actionButton("neu", "Neue Stichprobe ziehen", class = "btn-primary"),
      br(), br(),
      hinweis("Zieht neue Personen mit denselben Einstellungen."),
      textOutput("stichprobe_info"),
      hr(),
      helpText(
        "Simulierte Daten. X1 und X2 sind unkorreliert. Die Daten werden so erzeugt,",
        "dass die Regression mit zentrierten UVs genau die eingestellten Gewichte und",
        "die eingestellte Residualvarianz ergibt."
      )
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "reiter",
        tabPanel(
          "Regressionsgerade",
          value = "gerade",
          br(),
          p(satz(
            "Wie hängt", X$x1, "mit", Y, "zusammen, wenn der Moderator", X$x2,
            "einen bestimmten Wert hat? Verschiebt den Regler (oder startet die",
            "Animation mit ▶) und beobachtet, wie sich Intercept und Slope der Geraden ändern."
          )),
          wert_steuerung("wert_x2", paste("Wert des Moderators", X$x2)),
          plotOutput("gerade_x1", height = "470px"),
          helpText(
            "Punkte: Personen, Farbe = Wert von X2 (blau = niedrig, rot = hoch).",
            "Kräftig sind Personen mit X2 nahe am eingestellten Wert.",
            "Gestrichelte graue Linie: Gerade bei X2 = 0 (Slope = b1)."
          ),
          h4("Regressionsgleichung"),
          uiOutput("gleichung_x1")
        ),
        tabPanel(
          "Simple Slopes und Johnson-Neyman",
          value = "slopes",
          br(),
          h4("Simple Slopes"),
          p(satz(
            "Slope von", X$x1, "bei niedriger (M − 1 SD), mittlerer (M) und",
            "hoher (M + 1 SD) Ausprägung des Moderators", X$x2, ", mit",
            "95%-Konfidenzband."
          )),
          plotOutput("simple_slopes", height = "450px"),
          tableOutput("simple_slopes_tabelle"),
          hr(),
          h4("Johnson-Neyman-Plot"),
          p(satz(
            "Statt nur drei Werte des Moderators zu betrachten, zeigt der",
            "Johnson-Neyman-Plot den Slope von", X$x1, "für <i>alle</i> Werte",
            "von", X$x2, ". Wo das Konfidenzintervall die 0 nicht einschließt,",
            "ist der Slope signifikant."
          )),
          plotOutput("jn", height = "420px"),
          uiOutput("jn_text"),
          hr(),
          h4("Geschätztes Modell"),
          uiOutput("modell_formel"),
          tableOutput("modell_tabelle"),
          uiOutput("modellguete")
        ),
        tabPanel(
          "Prädiktor und Moderator vertauscht",
          value = "vertauscht",
          br(),
          p(satz(
            "Dieselbe Gleichung lässt sich auch nach", X$x2, "umstellen. Dann",
            "spielt", X$x1, "die Rolle des Moderators:", B[4], "beschreibt",
            "jetzt, wie sich der Slope von", X$x2, "mit", X$x1, "ändert.",
            "Mathematisch sind Prädiktor und Moderator also austauschbar. Was als",
            "Moderator interpretiert wird, ist eine Frage von Theorie und Fragestellung."
          )),
          wert_steuerung("wert_x1", paste("Wert von", X$x1, "(jetzt als Moderator)")),
          plotOutput("gerade_x2", height = "470px"),
          helpText(
            "Punkte: Personen, Farbe = Wert von X1 (blau = niedrig, rot = hoch).",
            "Kräftig sind Personen mit X1 nahe am eingestellten Wert.",
            "Gestrichelte graue Linie: Gerade bei X1 = 0 (Slope = b2)."
          ),
          h4("Regressionsgleichung"),
          uiOutput("gleichung_x2"),
          hr(),
          h4("Regressionsfläche"),
          p(satz(
            "Mit Interaktion ist die Regressionsfläche keine flache Ebene, sondern",
            "verdreht. Hält man", X$x2, "fest, erhält man eine Gerade für",
            X$x1, "(durchgezogen, wie im ersten Reiter); hält man",
            X$x1, "fest, eine Gerade für", X$x2, "(gestrichelt). Beide",
            "Geraden liegen auf derselben Fläche."
          )),
          sliderInput("drehung", "Blickwinkel drehen", min = -180, max = 180,
                      value = -40, step = 5, width = "100%"),
          hinweis("Dreht die Grafik um die senkrechte Achse."),
          plotOutput("flaeche", height = "520px")
        )
      )
    )
  )
)

# ---- Server -------------------------------------------------------------------

server <- function(input, output, session) {
  einstellungen <- debounce(reactive({
    list(
      b = c(input$b0, input$b1, input$b2, input$b3),
      n = input$n,
      var_e = input$var_e,
      sd_x1 = input$sd_x1,
      sd_x2 = input$sd_x2,
      zentriert = list(x1 = isTRUE(input$zentriert_x1), x2 = isTRUE(input$zentriert_x2)),
      mittelwerte = list(x1 = input$m_x1, x2 = input$m_x2),
      seed = input$neu + 1
    )
  }), 250)

  daten <- reactive({
    e <- einstellungen()
    d <- simuliere_daten(e$n, e$b, e$sd_x1, e$sd_x2, e$var_e, e$seed)
    analysedaten(d, e$zentriert, e$mittelwerte)
  })

  modell <- reactive(lm(y ~ x1 * x2, data = daten()))

  output$stichprobe_info <- renderText({
    paste0("Stichprobe Nr. ", einstellungen()$seed, ", N = ", einstellungen()$n)
  })

  # Regler für den Moderatorwert: Bereich M ± 3 SD, Knöpfe für M und M ± 1 SD.
  # Ändern sich Zentrierung, Mittelwert oder SD, bleibt der Regler an derselben
  # Stelle der Verteilung (z. B. bei M + 1 SD).
  for (var in c("x1", "x2")) {
    local({
      var <- var
      id <- paste0("wert_", var)
      skala <- function() {
        mitte <- if (isTRUE(input[[paste0("zentriert_", var)]])) 0 else input[[paste0("m_", var)]]
        c(mitte, input[[paste0("sd_", var)]])
      }
      alte_skala <- reactiveVal(c(0, 1))
      observeEvent(
        list(input[[paste0("zentriert_", var)]], input[[paste0("m_", var)]], input[[paste0("sd_", var)]]),
        {
          neu <- skala()
          alt <- alte_skala()
          alte_skala(neu)
          z <- (input[[id]] - alt[1]) / alt[2]
          updateSliderInput(session, id, min = neu[1] - 3 * neu[2], max = neu[1] + 3 * neu[2],
                            value = round(neu[1] + z * neu[2], 2))
        },
        ignoreInit = TRUE
      )
      for (knopf in c("niedrig", "mittel", "hoch")) {
        local({
          k <- c(niedrig = -1, mittel = 0, hoch = 1)[[knopf]]
          observeEvent(input[[paste0(id, "_", knopf)]], {
            s <- skala()
            updateSliderInput(session, id, value = s[1] + k * s[2])
          })
        })
      }
    })
  }

  # Reiter 1
  output$gerade_x1 <- renderPlot(
    zeichne_gerade(daten(), modell(), "x1", input$wert_x2, einstellungen()$zentriert)
  )
  output$gleichung_x1 <- renderUI({
    e <- einstellungen()
    gleichung(modell(), "x1", input$wert_x2, e$zentriert, e$mittelwerte)
  })

  # Reiter 2
  output$simple_slopes <- renderPlot(zeichne_simple_slopes(daten(), modell()))
  output$simple_slopes_tabelle <- renderTable(
    simple_slopes_tabelle(daten(), modell()),
    striped = TRUE, align = "lrrrrrrr"
  )
  output$jn <- renderPlot(zeichne_jn(daten(), modell()))
  output$jn_text <- renderUI(jn_text(daten(), modell()))
  output$modell_formel <- renderUI(HTML(modell_formel(einstellungen()$zentriert)))
  output$modell_tabelle <- renderTable(
    modell_tabelle(modell(), einstellungen()$zentriert),
    striped = TRUE, align = "llrrrr"
  )
  output$modellguete <- renderUI(modellguete_text(daten(), modell()))

  # Reiter 3
  output$gerade_x2 <- renderPlot(
    zeichne_gerade(daten(), modell(), "x2", input$wert_x1, einstellungen()$zentriert)
  )
  output$gleichung_x2 <- renderUI({
    e <- einstellungen()
    gleichung(modell(), "x2", input$wert_x1, e$zentriert, e$mittelwerte)
  })
  output$flaeche <- renderPlot(
    zeichne_flaeche(daten(), modell(), input$wert_x2, input$wert_x1, input$drehung)
  )
}

shinyApp(ui = ui, server = server)
