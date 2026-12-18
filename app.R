# ===================================================================
# INTERAKTIVNÍ SHINY APLIKACE: GENETICKÉ PARAMETRY (QG 3) - verze 1.0
# (Heritabilita, odpověď na selekci, podobnost příbuzných a studie dvojčat,
#  odhad z ANOVA (sire model, hierarchický design), genetické korelace)
# Vychází z textu "Genetické parametry v kvantitativní genetice" (T. Urban, MENDELU)
# Závislosti: pouze shiny a ggplot2 (shinythemes volitelně)
# ===================================================================

if (!requireNamespace("shiny", quietly = TRUE)) install.packages("shiny")
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")

library(shiny)
library(ggplot2)

if (utils::packageVersion("ggplot2") < "3.4.0") {
  stop("Aplikace vyžaduje balíček ggplot2 verze 3.4.0 nebo novější (parametr linewidth). ",
       "Aktualizujte jej příkazem install.packages(\"ggplot2\").")
}

app_theme <- if (requireNamespace("shinythemes", quietly = TRUE)) {
  shinythemes::shinytheme("cerulean")
} else {
  NULL
}

app_version <- "1.0"

# Barvy (Okabe-Ito, rozlišitelné i při poruchách barevného vidění)
COL <- c(A = "#0072B2", D = "#D55E00", G = "#56B4E9", E = "#009E73",
         I = "#CC79A7", P = "#444444", GE = "#E69F00")

# -------------------------------------------------------------------
# LOGO (soubor www/logo.png je volitelný)
# -------------------------------------------------------------------
logo_soubor <- "logo.png"
logo_odkaz  <- "https://umfgz.af.mendelu.cz"
logo_text   <- "MENDELU"
logo_vyska  <- 36

vytvor_logo_html <- function() {
  obsah <- if (file.exists(file.path("www", logo_soubor))) {
    tags$img(src = logo_soubor, alt = logo_text, style = paste0("height: ", logo_vyska, "px;"))
  } else {
    logo_text
  }
  as.character(tags$a(href = logo_odkaz, target = "_blank", rel = "noopener noreferrer",
                      class = "navbar-logo", title = logo_text, obsah))
}

js_string <- function(x) {
  # bezpečné vložení řetězce do JavaScriptu bez závislosti na jsonlite
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", " ", x)
  paste0("\"", x, "\"")
}

logo_js <- paste0(
  "var logoHtml = ", js_string(vytvor_logo_html()), ";\n",
  "$(function() { $('.navbar > .container-fluid').first().append(logoHtml); });"
)

app_css <- "
.navbar-logo { position: absolute; right: 15px; top: 0; height: 56px; display: flex;
  align-items: center; z-index: 1100; color: #fff; font-weight: bold; text-decoration: none; }
.navbar-logo:hover, .navbar-logo:focus { opacity: 0.85; color: #fff; text-decoration: none; }
@media (max-width: 767px) { .navbar-logo { right: 60px; } }
.formula-box { background-color: #f8f9fa; border: 1px solid #0072B2; border-radius: 6px;
  padding: 10px 14px; margin: 10px 0; font-family: 'Segoe UI', Arial, sans-serif; line-height: 1.7; }
.vbox { display: inline-block; min-width: 118px; margin: 4px 6px 4px 0; padding: 6px 12px;
  border-left: 4px solid #0072B2; background: #f8f9fa; border-radius: 4px; vertical-align: top; }
.vbox .lab { font-size: 0.8em; color: #555; }
.vbox .val { font-size: 1.25em; font-weight: bold; }
.note-box { background: #fff8e1; border-left: 4px solid #E69F00; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.ok-box { background: #e8f5e9; border-left: 4px solid #2e7d32; padding: 8px 12px;
  margin: 10px 0; border-radius: 4px; }
.r-code-box { background-color: #272822; color: #f8f8f2; border-radius: 6px; padding: 12px;
  font-family: 'Consolas', 'Courier New', monospace; font-size: 0.88em; overflow-x: auto; white-space: pre; }
.table { font-size: 0.95em; }
"

# -------------------------------------------------------------------
# POMOCNÉ FUNKCE (formátování)
# -------------------------------------------------------------------
fmt <- function(x, d = 2) {
  unname(ifelse(is.na(x), "NA", formatC(round(x, d) + 0, format = "f", digits = d, decimal.mark = ",")))
}
# Bezpečné semínko pro set.seed(): ošetří prázdné pole, desetinná, záporná a příliš velká čísla
# (set.seed vyžaduje celé číslo do 2^31 - 1; semínko se v kódu násobí a sčítá).
seed_int <- function(x, mult = 1, add = 0) {
  x <- if (is.null(x) || length(x) == 0 || is.na(x)) 1 else x
  as.integer((floor(abs(x)) %% 1000000) * mult + add)
}
fmt_p <- function(p) unname(ifelse(is.na(p), "NA", ifelse(p < 0.001, "< 0,001", fmt(p, 3))))
vbox <- function(label, value, col = "#0072B2") {
  div(class = "vbox", style = paste0("border-left-color:", col, ";"),
      div(class = "lab", HTML(label)), div(class = "val", value))
}
Vs <- function(s) paste0("<i>V</i><sub>", s, "</sub>")   # V s dolním indexem

# -------------------------------------------------------------------
# JÁDRO: HERITABILITA, SELEKCE, PŘÍBUZNÍ, ANOVA, KORELACE
# -------------------------------------------------------------------

# Intenzita selekce při selekci horního podílu p z normálního rozdělení
sel_i <- function(p) dnorm(qnorm(1 - p)) / p

# Složky variance a heritabilita
herit <- function(VA, VD, VI, VE) {
  VG <- VA + VD + VI
  VP <- VG + VE
  list(VA = VA, VD = VD, VI = VI, VE = VE, VG = VG, VP = VP,
       h2 = if (VP > 0) VA / VP else NA_real_,
       H2 = if (VP > 0) VG / VP else NA_real_)
}

# Odpověď na selekci (šlechtitelská rovnice)
sel_response <- function(h2, sdP, pr, L = 1, rIA = NULL) {
  i <- sel_i(pr)
  S <- i * sdP
  R <- h2 * S
  h <- sqrt(h2)
  if (is.null(rIA)) rIA <- h                  # selekce podle vlastního fenotypu
  sdA <- h * sdP
  dG_year <- i * rIA * sdA / L
  list(i = i, S = S, R = R, sdA = sdA, rIA = rIA, dG_year = dG_year,
       thr = qnorm(1 - pr) * sdP)
}

# Simulace jedné generace selekce (standardizovaný znak sd = 1, pak přeškálováno)
sim_sel <- function(N, h2, sdP, pr) {
  A <- rnorm(N, 0, sqrt(h2))
  E <- rnorm(N, 0, sqrt(1 - h2))
  P <- A + E
  sel <- P >= quantile(P, 1 - pr)
  c(S = (mean(P[sel]) - mean(P)) * sdP, R = (mean(A[sel]) - mean(A)) * sdP,
    n_sel = sum(sel))
}

# Očekávané podobnosti příbuzných (bez epistáze a bez inbreedingu)
# VEC = variance společného prostředí vlastních sourozenců a dvojčat
rel_expect <- function(VA, VD, VEC, VE) {
  VP <- VA + VD + VEC + VE
  h2 <- VA / VP
  cPO <- VA / 2
  cHS <- VA / 4
  cFS <- VA / 2 + VD / 4 + VEC
  cMZ <- VA + VD + VEC
  cDZ <- cFS
  rMZ <- cMZ / VP; rDZ <- cDZ / VP
  data.frame(
    metoda = c("Rodič–potomek (regrese na střední rodič)", "Polosourozenci (4t)",
               "Vlastní sourozenci (2t)", "Dvojčata MZ/DZ (Falconerův vzorec)"),
    kov = c(cPO, cHS, cFS, cMZ - cDZ),
    koef = c(VA / VP, cHS / VP, cFS / VP, rMZ - rDZ),
    odhad = c(VA / VP, 4 * cHS / VP, 2 * cFS / VP, 2 * (rMZ - rDZ)),
    stringsAsFactors = FALSE
  ) -> out
  attr(out, "h2") <- h2; attr(out, "rMZ") <- rMZ; attr(out, "rDZ") <- rDZ
  attr(out, "VP") <- VP
  out
}

twin_ace <- function(rMZ, rDZ) {
  c(h2 = 2 * (rMZ - rDZ), c2 = 2 * rDZ - rMZ, e2 = 1 - rMZ)
}

# Směrodatná chyba t a h2 (polosourozenecký design, přibližný vzorec)
se_t <- function(t, k, s) {
  t <- min(max(t, 0), 0.999)
  sqrt(2 * (1 - t)^2 * (1 + (k - 1) * t)^2 / (k * (k - 1) * (s - 1)))
}
se_h2_fun <- function(h2, k, s) 4 * se_t(h2 / 4, k, s)

# Sire model: jeden pokus (VP = 1, VA = h2); nevyvážený design = velikosti rodin ~ Poisson(k)
sire_one <- function(s, k, h2, unbal = FALSE) {
  VA <- h2
  nj <- if (unbal) pmax(2L, rpois(s, k)) else rep(as.integer(k), s)
  n <- sum(nj)
  fam <- rep(seq_len(s), nj)
  a <- rnorm(s, 0, sqrt(VA / 4))
  y <- a[fam] + rnorm(n, 0, sqrt(1 - VA / 4))
  means <- as.vector(rowsum(y, fam)) / nj
  gm <- mean(y)
  SSa <- sum(nj * (means - gm)^2)
  SSe <- sum((y - means[fam])^2)
  MSa <- SSa / (s - 1); MSe <- SSe / (n - s)
  n0 <- (n - sum(nj^2) / n) / (s - 1)
  s2s <- (MSa - MSe) / n0
  t_ic <- s2s / (s2s + MSe)
  list(s = s, n = n, SSa = SSa, SSe = SSe, dfa = s - 1, dfe = n - s, MSa = MSa, MSe = MSe,
       n0 = n0, s2s = s2s, s2e = MSe, t = t_ic, h2 = 4 * t_ic,
       se = 4 * se_t(t_ic, max(n0, 2), s))
}

# Výpočet z hodnot průměrných čtverců (sire model)
sire_from_ms <- function(MSa, MSe, s, k) {
  s2s <- (MSa - MSe) / k
  VP <- s2s + MSe
  t_ic <- s2s / VP
  list(s2s = s2s, s2e = MSe, VP = VP, t = t_ic, h2 = 4 * t_ic,
       se = 4 * se_t(t_ic, k, s))
}

# Hierarchický design (otec / matka v otci / potomek), vyvážený
# VE = variance individuálního prostředí; VEC = společné prostředí vrhu (matky)
hier_one <- function(p, d, k, VA, VD, VEC, VE) {
  sd_s <- sqrt(VA / 4)
  sd_d <- sqrt(VA / 4 + VD / 4 + VEC)
  sd_e <- sqrt(VA / 2 + 3 * VD / 4 + VE)
  s  <- rnorm(p, 0, sd_s)
  dm <- matrix(rnorm(p * d, 0, sd_d), p, d)
  e  <- array(rnorm(p * d * k, 0, sd_e), c(p, d, k))
  y  <- e + array(rep(s, d * k), c(p, d, k)) + array(rep(dm, k), c(p, d, k))
  ybar_ij <- apply(y, c(1, 2), mean)
  ybar_i  <- rowMeans(ybar_ij)
  gm <- mean(y)
  SSa <- d * k * sum((ybar_i - gm)^2)
  SSb <- k * sum((ybar_ij - ybar_i)^2)
  SSe <- sum((y - array(rep(ybar_ij, k), c(p, d, k)))^2)
  c(SSa = SSa, SSb = SSb, SSe = SSe,
    dfa = p - 1, dfb = p * (d - 1), dfe = p * d * (k - 1))
}

hier_from_ms <- function(MSa, MSb, MSe, n1, n3) {
  sig_d <- (MSb - MSe) / n1
  sig_s <- (MSa - MSb) / n3
  sig_e <- MSe
  VP <- sig_s + sig_d + sig_e
  list(sig_s = sig_s, sig_d = sig_d, sig_e = sig_e, VP = VP,
       h2_s = 4 * sig_s / VP, h2_d = 4 * sig_d / VP, h2_sd = 2 * (sig_s + sig_d) / VP)
}

hier_est <- function(x, k, d, p) {
  MSa <- x[["SSa"]] / x[["dfa"]]; MSb <- x[["SSb"]] / x[["dfb"]]; MSe <- x[["SSe"]] / x[["dfe"]]
  hier_from_ms(MSa, MSb, MSe, n1 = k, n3 = d * k)
}

# Genetické korelace
rP_decomp <- function(h2x, h2y, rA, rE) {
  g <- sqrt(h2x) * sqrt(h2y) * rA
  e <- sqrt(1 - h2x) * sqrt(1 - h2y) * rE
  c(gen = g, env = e, rP = g + e)
}

corr_resp <- function(i, h2x, h2y, rA, sdPy) {
  i * sqrt(h2x) * sqrt(h2y) * rA * sdPy
}

# Simulace dvou znaků: aditivní hodnoty (r_A) a prostředí (r_E), selekce na x
sim_corr <- function(N, h2x, h2y, rA, rE, sdPy, pr) {
  z1 <- rnorm(N); z2 <- rnorm(N); z3 <- rnorm(N); z4 <- rnorm(N)
  Ax <- sqrt(h2x) * z1
  Ay <- sqrt(h2y) * (rA * z1 + sqrt(1 - rA^2) * z2)
  Ex <- sqrt(1 - h2x) * z3
  Ey <- sqrt(1 - h2y) * (rE * z3 + sqrt(1 - rE^2) * z4)
  Px <- Ax + Ex; Py <- Ay + Ey
  sel <- Px >= quantile(Px, 1 - pr)
  list(df = data.frame(Ax = Ax, Ay = Ay, Px = Px, Py = Py * sdPy, sel = sel),
       CR_obs = (mean(Ay[sel]) - mean(Ay)) * sdPy,
       S_x = mean(Px[sel]) - mean(Px))
}

# Evolvabilita
evolv <- function(mean_x, VA, VP) {
  c(h2 = VA / VP, CVA = 100 * sqrt(VA) / mean_x, IA = VA / mean_x^2)
}

# -------------------------------------------------------------------
# UŽIVATELSKÉ ROZHRANÍ
# -------------------------------------------------------------------
help_seed <- "Stejné číslo dává stejné náhodné výsledky, jiné číslo dá jinou simulaci."

ui <- navbarPage(
  theme = app_theme,
  title = "QG 3: Genetické parametry",
  header = tags$head(tags$style(HTML(app_css)), tags$script(HTML(logo_js))),
  footer = tags$div(
    class = "text-muted",
    style = "text-align: center; padding: 12px; margin-top: 20px; border-top: 1px solid #ddd; font-size: 0.9em;",
    HTML(paste0("Autor: <b>Tomáš Urban</b>, UMFGZ, AF MENDELU © ", format(Sys.Date(), "%Y"),
                " (verze ", app_version, ") | ")),
    actionLink("btn_cite_modal", "Jak citovat tuto aplikaci", icon = icon("quote-right"),
               style = "font-weight: bold; color: #2c7be5;")
  ),

  # =================================================================
  # 0. ÚVOD
  # =================================================================
  tabPanel(
    "Úvod",
    fluidRow(column(
      10, offset = 1,
      h3("Genetické parametry: heritabilita, genetické korelace a metody jejich odhadu"),
      p("Aplikace doprovází text ", tags$i("Genetické parametry v kvantitativní genetice"),
        ". Geny nikdy nevidíme přímo, vidíme jen jejich efekt na fenotypy. Příbuzní jedinci ale sdílejí známou část genů, ",
        "a proto z míry jejich podobnosti lze zpětně vypočítat složky variance, heritabilitu a genetické korelace. ",
        "Na simulacích si můžete vyzkoušet, co tyto parametry znamenají a jak spolehlivě je lze odhadnout."),
      div(class = "formula-box", HTML(paste0(
        "<b>Heritabilita:</b> <i>h</i>² = ", Vs("A"), "/", Vs("P"), ", &nbsp; <i>H</i>² = ", Vs("G"), "/", Vs("P"),
        ", &nbsp; ", Vs("P"), " = ", Vs("A"), " + ", Vs("D"), " + ", Vs("I"), " + ", Vs("E"), "<br>",
        "<b>Odpověď na selekci:</b> <i>R</i> = <i>h</i>²<i>S</i>, &nbsp; <i>S</i> = <i>i</i>σ<sub>P</sub><br>",
        "<b>Polosourozenci:</b> <i>h</i>² = 4<i>t</i>, &nbsp; <b>Rodič–potomek:</b> <i>b</i> = <i>h</i>² (střední rodič)<br>",
        "<b>Fenotypová korelace:</b> <i>r</i><sub>P</sub> = <i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub> + ",
        "<i>e</i><sub>x</sub><i>e</i><sub>y</sub><i>r</i><sub>E</sub>, &nbsp; ",
        "<b>Korelovaná odpověď:</b> <i>CR</i><sub>y</sub> = <i>i</i><sub>x</sub><i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub>σ<sub>Py</sub>"))),
      h4("Obsah záložek"),
      tags$ol(
        tags$li(tags$b("Heritabilita:"), " složky variance, rozdíl ", HTML("<i>h</i>² a <i>H</i>²"),
                ", vliv prostředí a stresu, heritabilita versus evolvabilita."),
        tags$li(tags$b("Odpověď na selekci:"), " šlechtitelská rovnice, intenzita selekce, simulace jedné generace a realizovaná heritabilita."),
        tags$li(tags$b("Podobnost příbuzných:"), " očekávané kovariance, vychýlení odhadů při dominanci a společném prostředí, studie dvojčat (ACE)."),
        tags$li(tags$b("Odhad z ANOVA:"), " sire model a hierarchický design, přesnost odhadu a opakování pokusů, kalkulačky z tabulky ANOVA."),
        tags$li(tags$b("Genetické korelace:"), " rozklad fenotypové korelace, korelovaná odpověď na selekci a její ověření simulací."),
        tags$li(tags$b("Přehled:"), " vzorce, orientační hodnoty ", HTML("<i>h</i>²"), " a nejčastější omyly.")
      ),
      div(class = "note-box", HTML(paste0(
        "<b>Dvě hlavní poučení:</b> (1) heritabilita je vlastností znaku <i>v dané populaci a prostředí</i>, nikoli konstantou genů; ",
        "(2) odhady genetických parametrů z malých souborů jsou velmi nepřesné, proto simulace v záložkách 4 a 5 ukazují, ",
        "jak široce kolísají odhady při opakování téhož pokusu.")))
    ))
  ),

  # =================================================================
  # 1. HERITABILITA
  # =================================================================
  tabPanel(
    "1. Heritabilita",
    tabsetPanel(
      id = "h_tabs",
      tabPanel(
        "1A. Složky variance a vliv prostředí",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            selectInput("h_preset", "Příklad:",
                        choices = c("Vlastní nastavení" = "own",
                                    "Číselný příklad (aditivní 20, dominanční 6, epistatická 2, prostředí 72)" = "ex",
                                    "Drozofila: normální a stresující prostředí" = "dros",
                                    "Dvě stáda: stejná genetika, různé prostředí" = "herds")),
            h5("Genetické složky (prostředí A)"),
            numericInput("h_VA", HTML(paste0(Vs("A"), " (aditivní):")), value = 20, min = 0, step = 1),
            numericInput("h_VD", HTML(paste0(Vs("D"), " (dominance):")), value = 6, min = 0, step = 1),
            numericInput("h_VI", HTML(paste0(Vs("I"), " (epistáze):")), value = 2, min = 0, step = 1),
            h5("Prostředí"),
            numericInput("h_VE1", HTML(paste0(Vs("E"), " v prostředí A:")), value = 72, min = 0, step = 1),
            numericInput("h_VE2", HTML(paste0(Vs("E"), " v prostředí B:")), value = 144, min = 0, step = 1),
            sliderInput("h_g", "Násobek genetické variance v prostředí B:", min = 0.1, max = 2, value = 1, step = 0.05),
            helpText("Hodnota 1 znamená, že obě prostředí mají stejnou genetickou variabilitu. ",
                     "Stres může genetickou variabilitu i měnit (viz příklad drozofily).")
          ),
          mainPanel(
            width = 8,
            h4("Prostředí A"), uiOutput("h_boxA"),
            h4("Prostředí B"), uiOutput("h_boxB"),
            fluidRow(
              column(6, plotOutput("h_bars", height = "340px")),
              column(6, plotOutput("h_curve", height = "340px"))
            ),
            uiOutput("h_interp")
          )
        )
      ),
      tabPanel(
        "1B. Heritabilita vs. evolvabilita",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            h5("Znak 1 (např. morfologie)"),
            numericInput("ev_m1", "Průměr znaku:", value = 50, min = 0.1, step = 1),
            numericInput("ev_VA1", HTML(paste0(Vs("A"), ":")), value = 5, min = 0, step = 0.5),
            numericInput("ev_VP1", HTML(paste0(Vs("P"), ":")), value = 10, min = 0.1, step = 0.5),
            h5("Znak 2 (např. znak zdatnosti)"),
            numericInput("ev_m2", "Průměr znaku:", value = 10, min = 0.1, step = 1),
            numericInput("ev_VA2", HTML(paste0(Vs("A"), ":")), value = 0.5, min = 0, step = 0.1),
            numericInput("ev_VP2", HTML(paste0(Vs("P"), ":")), value = 5, min = 0.1, step = 0.5),
            div(class = "formula-box", style = "font-size:0.9em;", HTML(paste0(
              "<i>CV</i><sub>A</sub> = 100 σ<sub>A</sub> / průměr, &nbsp; <i>I</i><sub>A</sub> = ", Vs("A"), " / průměr²")))
          ),
          mainPanel(
            width = 8,
            tableOutput("ev_table"),
            plotOutput("ev_plot", height = "320px"),
            uiOutput("ev_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 2. ODPOVĚĎ NA SELEKCI
  # =================================================================
  tabPanel(
    "2. Odpověď na selekci",
    tabsetPanel(
      id = "sl_tabs",
      tabPanel(
        "2A. Šlechtitelská rovnice",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("sl_h2", HTML("Heritabilita <i>h</i>²:"), min = 0.05, max = 0.95, value = 0.30, step = 0.05),
            numericInput("sl_mean", "Průměr základní populace:", value = 7000, step = 100),
            numericInput("sl_sd", HTML("Fenotypová směrodatná odchylka σ<sub>P</sub>:"), value = 700, min = 1, step = 10),
            sliderInput("sl_p", "Podíl vybraných zvířat:", min = 0.01, max = 0.9, value = 0.10, step = 0.01),
            numericInput("sl_L", HTML("Generační interval <i>L</i> (roky):"), value = 5, min = 0.5, step = 0.5),
            checkboxInput("sl_own", HTML("Selekce podle vlastního fenotypu (přesnost <i>r</i><sub>IA</sub> = <i>h</i>)"), value = TRUE),
            conditionalPanel("!input.sl_own",
                             sliderInput("sl_rIA", HTML("Přesnost selekce <i>r</i><sub>IA</sub>:"), min = 0.1, max = 1, value = 0.7, step = 0.05)),
            hr(),
            h5("Simulace jedné generace"),
            sliderInput("sl_N", "Počet zvířat v simulaci:", min = 200, max = 20000, value = 2000, step = 200),
            numericInput("sl_seed", "Počáteční hodnota generátoru (seed):", value = 1, min = 1, max = 999999, step = 1),
            helpText(help_seed),
            actionButton("sl_go", "Nová simulace", class = "btn-primary", icon = icon("refresh"))
          ),
          mainPanel(
            width = 8,
            uiOutput("sl_boxes"),
            fluidRow(
              column(6, plotOutput("sl_plot", height = "360px")),
              column(6, plotOutput("sl_curve", height = "360px"))
            ),
            h4("Očekávání a simulace"),
            tableOutput("sl_sim"),
            uiOutput("sl_interp")
          )
        )
      ),
      tabPanel(
        "2B. Realizovaná heritabilita",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            numericInput("rr_m0", "Průměr základní populace:", value = 500, step = 10),
            numericInput("rr_ms", "Průměr vybraných rodičů:", value = 600, step = 10),
            numericInput("rr_mo", "Průměr potomků vybraných rodičů:", value = 530, step = 10)
          ),
          mainPanel(
            width = 8,
            uiOutput("rr_boxes"),
            plotOutput("rr_plot", height = "300px"),
            uiOutput("rr_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 3. PODOBNOST PŘÍBUZNÝCH
  # =================================================================
  tabPanel(
    "3. Podobnost příbuzných",
    tabsetPanel(
      id = "rel_tabs",
      tabPanel(
        "3A. Očekávané podobnosti a vychýlení odhadů",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            numericInput("rel_VA", HTML(paste0(Vs("A"), ":")), value = 20, min = 0, step = 1),
            numericInput("rel_VD", HTML(paste0(Vs("D"), " (dominance):")), value = 0, min = 0, step = 1),
            numericInput("rel_VEC", HTML(paste0(Vs("EC"), " (společné prostředí sourozenců):")), value = 0, min = 0, step = 1),
            numericInput("rel_VE", HTML(paste0(Vs("E"), " (individuální prostředí):")), value = 80, min = 0, step = 1),
            div(class = "formula-box", style = "font-size:0.9em;", HTML(paste0(
              "Kovariance: rodič–potomek ½", Vs("A"), "; polosourozenci ¼", Vs("A"),
              "; vlastní sourozenci a dvojčata DZ ½", Vs("A"), " + ¼", Vs("D"), " + ", Vs("EC"),
              "; dvojčata MZ ", Vs("A"), " + ", Vs("D"), " + ", Vs("EC"), ".")))
          ),
          mainPanel(
            width = 8,
            uiOutput("rel_boxes"),
            tableOutput("rel_table"),
            plotOutput("rel_plot", height = "300px"),
            uiOutput("rel_interp")
          )
        )
      ),
      tabPanel(
        "3B. Studie dvojčat (ACE)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("tw_mz", HTML("Korelace monozygotních dvojčat <i>r</i><sub>MZ</sub>:"), min = 0, max = 1, value = 0.85, step = 0.01),
            sliderInput("tw_dz", HTML("Korelace dizygotních dvojčat <i>r</i><sub>DZ</sub>:"), min = 0, max = 1, value = 0.50, step = 0.01),
            div(class = "formula-box", style = "font-size:0.9em;", HTML(
              "<i>h</i>² = 2(<i>r</i><sub>MZ</sub> − <i>r</i><sub>DZ</sub>)<br><i>c</i>² = 2<i>r</i><sub>DZ</sub> − <i>r</i><sub>MZ</sub><br><i>e</i>² = 1 − <i>r</i><sub>MZ</sub>"))
          ),
          mainPanel(
            width = 8,
            uiOutput("tw_boxes"),
            plotOutput("tw_plot", height = "280px"),
            uiOutput("tw_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 4. ODHAD Z ANOVA
  # =================================================================
  tabPanel(
    "4. Odhad z ANOVA",
    tabsetPanel(
      id = "an_tabs",
      tabPanel(
        "4A. Sire model (polosourozenci)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("sr_h2", HTML("Skutečná heritabilita <i>h</i>² (<i>V</i><sub>P</sub> = 1):"), min = 0.05, max = 0.9, value = 0.25, step = 0.05),
            h5("Váš pokus"),
            sliderInput("sr_s", "Počet otců:", min = 5, max = 300, value = 20, step = 5),
            sliderInput("sr_k", "Potomků na otce:", min = 3, max = 50, value = 10, step = 1),
            checkboxInput("sr_unbal", "Nevyvážený design (velikosti rodin kolísají)", value = FALSE),
            h5("Porovnávaný pokus"),
            sliderInput("sr_s2", "Počet otců:", min = 5, max = 300, value = 200, step = 5),
            sliderInput("sr_k2", "Potomků na otce:", min = 3, max = 50, value = 10, step = 1),
            numericInput("sr_seed", "Počáteční hodnota generátoru (seed):", value = 1, min = 1, max = 999999, step = 1),
            helpText(help_seed),
            actionButton("sr_go", "Nový pokus", class = "btn-primary", icon = icon("refresh")),
            actionButton("sr_rep", "Opakovat 1000×", class = "btn-success", icon = icon("repeat"))
          ),
          mainPanel(
            width = 8,
            h4("Tabulka ANOVA jednoho pokusu"),
            tableOutput("sr_anova"),
            uiOutput("sr_boxes"),
            h4("Rozdělení odhadů při 1000 opakováních"),
            plotOutput("sr_hist", height = "320px"),
            tableOutput("sr_rep_table"),
            h4("Směrodatná chyba odhadu h² (přibližný vzorec)"),
            tableOutput("sr_se_grid"),
            h4("Kalkulačka z průměrných čtverců"),
            fluidRow(
              column(2, numericInput("sc_MSa", HTML("MS<sub>a</sub>"), 30)),
              column(2, numericInput("sc_MSe", HTML("MS<sub>e</sub>"), 20)),
              column(2, numericInput("sc_s", "Počet otců", 20, min = 2)),
              column(3, numericInput("sc_k", "Potomků na otce (n₀)", 10, min = 2))
            ),
            uiOutput("sc_out"),
            uiOutput("sr_interp")
          )
        )
      ),
      tabPanel(
        "4B. Hierarchický design (otec/matka)",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            h5("Skutečné složky variance"),
            numericInput("hr_VA", HTML(paste0(Vs("A"), ":")), value = 1, min = 0, step = 0.1),
            numericInput("hr_VD", HTML(paste0(Vs("D"), ":")), value = 0, min = 0, step = 0.1),
            numericInput("hr_VEC", HTML(paste0(Vs("EC"), " (společné prostředí vrhu):")), value = 0, min = 0, step = 0.1),
            numericInput("hr_VE", HTML(paste0(Vs("E"), " (individuální prostředí):")), value = 3, min = 0, step = 0.1),
            h5("Design"),
            sliderInput("hr_p", "Počet otců:", min = 5, max = 200, value = 50, step = 5),
            sliderInput("hr_d", "Matek na otce:", min = 2, max = 10, value = 4, step = 1),
            sliderInput("hr_k", "Potomků na matku:", min = 2, max = 20, value = 5, step = 1),
            numericInput("hr_seed", "Počáteční hodnota generátoru (seed):", value = 1, min = 1, max = 999999, step = 1),
            helpText(help_seed),
            actionButton("hr_go", "Nový pokus", class = "btn-primary", icon = icon("refresh")),
            actionButton("hr_rep", "Opakovat 500×", class = "btn-success", icon = icon("repeat"))
          ),
          mainPanel(
            width = 8,
            uiOutput("hr_true"),
            h4("Tabulka ANOVA jednoho pokusu"),
            tableOutput("hr_anova"),
            tableOutput("hr_est"),
            h4("Rozdělení odhadů při 500 opakováních"),
            plotOutput("hr_hist", height = "320px"),
            tableOutput("hr_rep_table"),
            h4("Kalkulačka z průměrných čtverců"),
            fluidRow(
              column(2, numericInput("hc_MSa", HTML("MS<sub>a</sub>"), 50)),
              column(2, numericInput("hc_MSb", HTML("MS<sub>b</sub>"), 26)),
              column(2, numericInput("hc_MSe", HTML("MS<sub>e</sub>"), 20)),
              column(3, numericInput("hc_n1", "n₁ (potomků na matku)", 4, min = 1)),
              column(3, numericInput("hc_n3", "n₃ (potomků na otce)", 12, min = 1))
            ),
            uiOutput("hc_out"),
            uiOutput("hr_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 5. GENETICKÉ KORELACE
  # =================================================================
  tabPanel(
    "5. Genetické korelace",
    tabsetPanel(
      id = "gc_tabs",
      tabPanel(
        "5A. Rozklad fenotypové korelace",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            sliderInput("gc_hx", HTML("Heritabilita znaku x <i>h</i>²<sub>x</sub>:"), min = 0.02, max = 0.95, value = 0.20, step = 0.01),
            sliderInput("gc_hy", HTML("Heritabilita znaku y <i>h</i>²<sub>y</sub>:"), min = 0.02, max = 0.95, value = 0.20, step = 0.01),
            sliderInput("gc_rA", HTML("Genetická korelace <i>r</i><sub>A</sub>:"), min = -0.99, max = 0.99, value = 0.5, step = 0.01),
            sliderInput("gc_rE", HTML("Prostředová korelace <i>r</i><sub>E</sub>:"), min = -0.99, max = 0.99, value = -0.25, step = 0.01),
            hr(),
            h5("Korelovaná odpověď na selekci znaku x"),
            sliderInput("gc_p", "Podíl vybraných zvířat:", min = 0.01, max = 0.9, value = 0.10, step = 0.01),
            numericInput("gc_sdPy", HTML("σ<sub>Py</sub> (fenotypová sm. odchylka znaku y):"), value = 5, min = 0.1, step = 0.5)
          ),
          mainPanel(
            width = 8,
            uiOutput("gc_boxes"),
            fluidRow(
              column(6, plotOutput("gc_bars", height = "340px")),
              column(6, plotOutput("gc_curve", height = "340px"))
            ),
            uiOutput("gc_interp")
          )
        )
      ),
      tabPanel(
        "5B. Ověření simulací",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            p("Používá parametry ze záložky 5A (heritability, ", HTML("<i>r</i><sub>A</sub>, <i>r</i><sub>E</sub>"),
              ", podíl vybraných, σ", tags$sub("Py"), ")."),
            sliderInput("gs_N", "Počet zvířat:", min = 500, max = 50000, value = 5000, step = 500),
            numericInput("gs_seed", "Počáteční hodnota generátoru (seed):", value = 1, min = 1, max = 999999, step = 1),
            helpText(help_seed),
            actionButton("gs_go", "Nová simulace", class = "btn-primary", icon = icon("refresh"))
          ),
          mainPanel(
            width = 8,
            uiOutput("gs_boxes"),
            fluidRow(
              column(6, plotOutput("gs_scatterP", height = "340px")),
              column(6, plotOutput("gs_scatterA", height = "340px"))
            ),
            tableOutput("gs_table"),
            uiOutput("gs_interp")
          )
        )
      )
    )
  ),

  # =================================================================
  # 6. PŘEHLED
  # =================================================================
  tabPanel(
    "6. Přehled",
    fluidRow(column(
      10, offset = 1,
      h3("Souhrn vzorců"),
      tableOutput("ref_table"),
      h3("Orientační hodnoty heritability"),
      tableOutput("ref_h2"),
      h3("Nejčastější omyly"),
      tags$ul(
        tags$li(HTML("<i>h</i>² = 0 neznamená, že znak geny neovlivňují; <i>h</i>² = 1 neznamená, že prostředí nemá vliv.")),
        tags$li("Heritabilita se týká populace a prostředí, nikoli jedince, a nevypovídá o tom, jak se změní průměr znaku po zlepšení prostředí."),
        tags$li(HTML("Vysoká <i>h</i>² neznamená, že znak nelze změnit prostředím (výška člověka: <i>h</i>² ≈ 0,8, přesto vzrostla vlivem výživy).")),
        tags$li(HTML("Odhad <i>h</i>² může vyjít mimo interval 0–1; skutečná hodnota v něm leží vždy.")),
        tags$li("Fenotypová korelace není genetická korelace; při nízké heritabilitě v ní převažuje prostředí."),
        tags$li("Nízká heritabilita znaků zdatnosti neznamená málo genetické variability (viz evolvabilita).")
      ),
      h4("Poznámka k použitým modelům"),
      p("Všechny simulace předpokládají aditivní model s nezávislými složkami variance, normální rozdělení a náhodné párování. ",
        "Praktické odhady se dnes provádějí modelem zvířete (animal model) metodou REML nebo Bayesovsky, případně z genomových dat ",
        "(GREML, GBLUP); principy z této aplikace (podobnost příbuzných, rozklad variance, přesnost odhadu) tím platí beze změny.")
    ))
  )
)

# -------------------------------------------------------------------
# SERVEROVÁ LOGIKA
# -------------------------------------------------------------------
nz <- function(x, default = 0) ifelse(is.null(x) || is.na(x), default, x)

server <- function(input, output, session) {

  base_theme <- theme_minimal(base_size = 13) + theme(legend.position = "bottom")

  observeEvent(input$btn_cite_modal, {
    showModal(modalDialog(
      title = "Jak citovat tuto aplikaci", size = "m", easyClose = TRUE, footer = modalButton("Zavřít"),
      p("Pokud aplikaci využijete ve své práci nebo výuce, citujte ji prosím následovně:"),
      tags$b("APA 7:"),
      div(style = "background: #f4f6f8; border-left: 3px solid #28a745; padding: 8px 12px; margin: 5px 0 10px 0; font-family: monospace; font-size: 0.9em;",
          paste0("Urban, T. (", format(Sys.Date(), "%Y"),
                 "). QG 3: Genetické parametry [Interaktivní webová aplikace]. ",
                 "Mendelova univerzita v Brně. [doplňte adresu po nasazení]"))
    ))
  })

  # =================================================================
  # 1A. SLOŽKY VARIANCE A VLIV PROSTŘEDÍ
  # =================================================================
  observeEvent(input$h_preset, {
    pr <- switch(input$h_preset,
                 ex = c(20, 6, 2, 72, 144, 1),
                 dros = c(2, 0, 0, 0.9, 9.2, 0.455),
                 herds = c(10, 0, 0, 10, 40, 1), NULL)
    if (!is.null(pr)) {
      updateNumericInput(session, "h_VA", value = pr[1]); updateNumericInput(session, "h_VD", value = pr[2])
      updateNumericInput(session, "h_VI", value = pr[3]); updateNumericInput(session, "h_VE1", value = pr[4])
      updateNumericInput(session, "h_VE2", value = pr[5]); updateSliderInput(session, "h_g", value = pr[6])
    }
  })

  h_sc <- reactive({
    gB <- nz(input$h_g, 1)
    A <- herit(nz(input$h_VA), nz(input$h_VD), nz(input$h_VI), nz(input$h_VE1))
    B <- herit(nz(input$h_VA) * gB, nz(input$h_VD) * gB, nz(input$h_VI) * gB, nz(input$h_VE2))
    list(A = A, B = B)
  })

  herit_boxes <- function(x) {
    tagList(
      vbox(Vs("A"), fmt(x$VA, 2), COL["A"]), vbox(Vs("D"), fmt(x$VD, 2), COL["D"]),
      vbox(Vs("I"), fmt(x$VI, 2), COL["I"]), vbox(Vs("E"), fmt(x$VE, 2), COL["E"]),
      vbox(Vs("P"), fmt(x$VP, 2), COL["P"]),
      vbox("<i>h</i>² = <i>V</i><sub>A</sub>/<i>V</i><sub>P</sub>", fmt(x$h2, 3), COL["A"]),
      vbox("<i>H</i>² = <i>V</i><sub>G</sub>/<i>V</i><sub>P</sub>", fmt(x$H2, 3), COL["G"])
    )
  }
  output$h_boxA <- renderUI(herit_boxes(h_sc()$A))
  output$h_boxB <- renderUI(herit_boxes(h_sc()$B))

  output$h_bars <- renderPlot({
    s <- h_sc()
    mk <- function(x, nm) data.frame(Prostredi = nm, Slozka = c("V_A", "V_D", "V_I", "V_E"),
                                     V = c(x$VA, x$VD, x$VI, x$VE))
    df <- rbind(mk(s$A, "A"), mk(s$B, "B"))
    df$Slozka <- factor(df$Slozka, levels = c("V_E", "V_I", "V_D", "V_A"))
    lab <- data.frame(Prostredi = c("A", "B"), y = c(s$A$VP, s$B$VP),
                      txt = paste0("h² = ", fmt(c(s$A$h2, s$B$h2), 2)))
    ggplot(df, aes(Prostredi, V, fill = Slozka)) +
      geom_col(width = 0.6) +
      geom_text(data = lab, aes(Prostredi, y, label = txt), inherit.aes = FALSE, vjust = -0.5, fontface = "bold") +
      scale_fill_manual(values = c(V_A = COL[["A"]], V_D = COL[["D"]], V_I = COL[["I"]], V_E = COL[["E"]]),
                        breaks = c("V_A", "V_D", "V_I", "V_E"), labels = expression(V[A], V[D], V[I], V[E])) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
      labs(title = "Složky fenotypové variance", x = "Prostředí", y = "Variance", fill = "Složka") +
      base_theme
  })

  output$h_curve <- renderPlot({
    s <- h_sc()
    ve_max <- max(s$A$VE, s$B$VE, 1) * 1.6
    ve <- seq(0, ve_max, length.out = 200)
    cv <- function(x, nm) data.frame(VE = ve, h2 = if (x$VG + x$VE >= 0) x$VA / (x$VG + ve) else NA, Prostredi = nm)
    df <- rbind(cv(s$A, "A"), cv(s$B, "B"))
    df$h2[!is.finite(df$h2)] <- NA
    pt <- data.frame(VE = c(s$A$VE, s$B$VE), h2 = c(s$A$h2, s$B$h2), Prostredi = c("A", "B"))
    ggplot(df, aes(VE, h2, colour = Prostredi)) +
      geom_line(linewidth = 1.1) +
      geom_point(data = pt, size = 4) +
      scale_colour_manual(values = c(A = COL[["A"]], B = COL[["D"]])) +
      scale_y_continuous(limits = c(0, 1)) +
      labs(title = "Heritabilita klesá s rostoucí variancí prostředí",
           x = expression("Variance prostředí " * V[E]), y = expression(h^2), colour = "Prostředí") +
      base_theme
  })

  output$h_interp <- renderUI({
    s <- h_sc(); gB <- nz(input$h_g, 1)
    txt <- paste0("Heritabilita v prostředí A je ", fmt(s$A$h2, 3), ", v prostředí B ", fmt(s$B$h2, 3), ". ")
    if (abs(gB - 1) < 1e-9 && s$A$VE != s$B$VE) {
      txt <- paste0(txt, "Genetická variance je v obou prostředích stejná, a přesto se <i>h</i>² liší: mění se pouze ",
                    Vs("E"), " ve jmenovateli. Heritabilita je tedy vlastností znaku <b>v dané populaci a prostředí</b>, nikoli konstantou genů. ",
                    "Dobrý management (nízké ", Vs("E"), ") heritabilitu zvyšuje, špatný ji snižuje.")
    } else if (abs(gB - 1) > 1e-9) {
      txt <- paste0(txt, "Mezi prostředími se mění nejen ", Vs("E"), ", ale i genetická variance (násobek ", fmt(gB, 2), "). ",
                    "Pokles <i>h</i>² má proto dvě příčiny: nárůst ", Vs("E"),
                    " ve jmenovateli a změnu genetické variance. V příkladu drozofily se ", Vs("E"),
                    " zvýšila zhruba desetinásobně a genetická variance klesla přibližně na polovinu.")
    }
    txt <- paste0(txt, " Rozdíl <i>H</i>² − <i>h</i>² (prostředí A: ", fmt(s$A$H2 - s$A$h2, 3),
                  ") tvoří neaditivní variance ", Vs("D"), " + ", Vs("I"), ", která se na potomstvo nepřenáší spolehlivě.")
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  # =================================================================
  # 1B. EVOLVABILITA
  # =================================================================
  ev_vals <- reactive({
    a <- evolv(nz(input$ev_m1, 1), nz(input$ev_VA1), nz(input$ev_VP1, 1))
    b <- evolv(nz(input$ev_m2, 1), nz(input$ev_VA2), nz(input$ev_VP2, 1))
    list(a = a, b = b)
  })

  output$ev_table <- renderTable({
    v <- ev_vals()
    data.frame(Znak = c("Znak 1", "Znak 2"),
               `<i>h</i>² = <i>V</i><sub>A</sub> / <i>V</i><sub>P</sub>` = fmt(c(v$a["h2"], v$b["h2"]), 3),
               `<i>CV</i><sub>A</sub> (%)` = fmt(c(v$a["CVA"], v$b["CVA"]), 2),
               `<i>I</i><sub>A</sub> = <i>V</i><sub>A</sub> / průměr²` = fmt(c(v$a["IA"], v$b["IA"]), 4),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lccc", sanitize.text.function = function(x) x)

  output$ev_plot <- renderPlot({
    v <- ev_vals()
    df <- data.frame(Znak = rep(c("Znak 1", "Znak 2"), 3),
                     Mira = factor(rep(c("h^2", "CV[A]~'(%)'", "I[A]"), each = 2), levels = c("h^2", "CV[A]~'(%)'", "I[A]")),
                     hodnota = c(v$a["h2"], v$b["h2"], v$a["CVA"], v$b["CVA"], v$a["IA"], v$b["IA"]))
    ggplot(df, aes(Znak, hodnota, fill = Znak)) +
      geom_col(width = 0.6) +
      facet_wrap(~Mira, scales = "free_y", labeller = label_parsed) +
      scale_fill_manual(values = c("Znak 1" = COL[["G"]], "Znak 2" = COL[["D"]])) +
      labs(x = NULL, y = NULL, title = "Heritabilita a míry evolvability") +
      base_theme + theme(legend.position = "none")
  })

  output$ev_interp <- renderUI({
    v <- ev_vals()
    txt <- paste0("Znak 1 má <i>h</i>² = ", fmt(v$a["h2"], 2), " a <i>I</i><sub>A</sub> = ", fmt(v$a["IA"], 4),
                  "; znak 2 má <i>h</i>² = ", fmt(v$b["h2"], 2), " a <i>I</i><sub>A</sub> = ", fmt(v$b["IA"], 4), ". ")
    if ((v$a["h2"] - v$b["h2"]) * (v$a["IA"] - v$b["IA"]) < 0) {
      txt <- paste0(txt, "Pořadí podle heritability a podle evolvability je <b>opačné</b>: znak s nižší <i>h</i>² má vyšší aditivní variabilitu ",
                    "vyjádřenou vzhledem k průměru. Nízká heritabilita je způsobena velkou variancí prostředí v jmenovateli, ",
                    "nikoli nedostatkem genetické variability (typické pro znaky zdatnosti, Houle 1992).")
    } else {
      txt <- paste0(txt, "V tomto nastavení řadí oba ukazatele znaky stejně. Zkuste zvýšit ", Vs("P"),
                    " u znaku 2: heritabilita klesne, ale <i>I</i><sub>A</sub> se nezmění, protože na ", Vs("P"), " nezávisí.")
    }
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  # =================================================================
  # 2A. ŠLECHTITELSKÁ ROVNICE
  # =================================================================
  sl_v <- reactive({
    req(input$sl_h2, input$sl_sd, input$sl_p)
    sel_response(input$sl_h2, input$sl_sd, input$sl_p, nz(input$sl_L, 1),
                 rIA = if (isTRUE(input$sl_own)) NULL else input$sl_rIA)
  })

  output$sl_boxes <- renderUI({
    v <- sl_v(); m <- nz(input$sl_mean)
    tagList(
      vbox("intenzita selekce <i>i</i>", fmt(v$i, 3), COL["A"]),
      vbox("selekční diferenciál <i>S</i>", fmt(v$S, 1), COL["D"]),
      vbox("odpověď <i>R</i> = <i>h</i>²<i>S</i>", fmt(v$R, 1), COL["G"]),
      vbox("očekávaný průměr potomků", fmt(m + v$R, 1), "#444444"),
      vbox("σ<sub>A</sub>", fmt(v$sdA, 1), COL["A"]),
      vbox("Δ<i>G</i> za rok", fmt(v$dG_year, 2), COL["E"])
    )
  })

  output$sl_plot <- renderPlot({
    v <- sl_v(); m <- nz(input$sl_mean); sd <- input$sl_sd
    x <- seq(m - 4 * sd, m + 4 * sd, length.out = 400)
    df <- data.frame(x = x, y = dnorm(x, m, sd))
    thr <- m + v$thr
    vl <- data.frame(x = c(m, m + v$S, m + v$R),
                     Velicina = factor(c("Průměr populace", "Průměr vybraných rodičů (S)", "Očekávaný průměr potomků (R)"),
                                       levels = c("Průměr populace", "Průměr vybraných rodičů (S)", "Očekávaný průměr potomků (R)")))
    ggplot(df, aes(x, y)) +
      geom_area(data = subset(df, x >= thr), fill = COL["D"], alpha = 0.35) +
      geom_line(linewidth = 1) +
      geom_vline(data = vl, aes(xintercept = x, colour = Velicina, linetype = Velicina), linewidth = 1) +
      scale_colour_manual(values = c("#444444", COL[["D"]], COL[["A"]])) +
      scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
      guides(colour = guide_legend(nrow = 3), linetype = guide_legend(nrow = 3)) +
      labs(title = "Selekce horního podílu populace", x = "Hodnota znaku", y = "Hustota") +
      base_theme + theme(legend.title = element_blank())
  })

  output$sl_curve <- renderPlot({
    sd <- input$sl_sd; h2g <- seq(0.02, 0.98, length.out = 100)
    ps <- c(0.5, 0.2, 0.1, 0.01)
    df <- do.call(rbind, lapply(ps, function(p) data.frame(h2 = h2g, R = h2g * sel_i(p) * sd,
                                                           Podil = paste0("vybráno ", 100 * p, " %"))))
    df$Podil <- factor(df$Podil, levels = unique(df$Podil))
    v <- sl_v()
    ggplot(df, aes(h2, R, colour = Podil)) +
      geom_line(linewidth = 1) +
      annotate("point", x = input$sl_h2, y = v$R, size = 4.5, shape = 18) +
      labs(title = "Odpověď na selekci v závislosti na h²", x = "h²", y = "Odpověď R za generaci", colour = NULL) +
      base_theme
  })

  sl_simres <- reactive({
    input$sl_go
    req(input$sl_N)
    set.seed(seed_int(input$sl_seed, 1, 101 * nz(input$sl_go, 0)))
    sim_sel(input$sl_N, input$sl_h2, input$sl_sd, input$sl_p)
  })

  output$sl_sim <- renderTable({
    v <- sl_v(); s <- sl_simres()
    data.frame(Veličina = c("Selekční diferenciál S", "Odpověď R (zvýšení průměru plemenných hodnot)", "R / S (realizovaná heritabilita)"),
               `Očekávání` = c(fmt(v$S, 1), fmt(v$R, 1), fmt(input$sl_h2, 3)),
               `Simulace` = c(fmt(s["S"], 1), fmt(s["R"], 1), fmt(s["R"] / s["S"], 3)),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrr")

  output$sl_interp <- renderUI({
    v <- sl_v()
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Z populace se vybere horních ", fmt(100 * input$sl_p, 0), " % zvířat; průměr vybraných se od průměru populace liší o <i>S</i> = <i>i</i>σ<sub>P</sub> = ",
      fmt(v$S, 1), ". Potomstvo ale získá jen tu část rozdílu, která je aditivně genetická: <i>R</i> = <i>h</i>²<i>S</i> = ", fmt(v$R, 1),
      ". Simulace (jen několik tisíc zvířat) se od očekávání mírně liší výběrovou chybou. ",
      "Genetický pokrok za rok ", fmt(v$dG_year, 2), " lze zvýšit čtyřmi cestami: zvýšit intenzitu selekce <i>i</i> (vybírat menší podíl), zvýšit přesnost <i>r</i><sub>IA</sub> ",
      "(BLUP, genomická selekce, informace příbuzných), využít větší σ<sub>A</sub> nebo zkrátit generační interval <i>L</i>.")))
  })

  # =================================================================
  # 2B. REALIZOVANÁ HERITABILITA
  # =================================================================
  rr <- reactive({
    S <- nz(input$rr_ms) - nz(input$rr_m0); R <- nz(input$rr_mo) - nz(input$rr_m0)
    list(S = S, R = R, h2 = if (abs(S) > 1e-12) R / S else NA_real_)
  })

  output$rr_boxes <- renderUI({
    r <- rr()
    tagList(vbox("selekční diferenciál <i>S</i>", fmt(r$S, 2), COL["D"]),
            vbox("odpověď <i>R</i>", fmt(r$R, 2), COL["A"]),
            vbox("realizovaná <i>h</i>² = <i>R</i>/<i>S</i>", fmt(r$h2, 3), COL["G"]))
  })

  output$rr_plot <- renderPlot({
    r <- rr()
    df <- data.frame(Velicina = factor(c("S (rodiče − populace)", "R (potomci − populace)"),
                                       levels = c("S (rodiče − populace)", "R (potomci − populace)")),
                     hodnota = c(r$S, r$R))
    ggplot(df, aes(Velicina, hodnota, fill = Velicina)) +
      geom_col(width = 0.5) +
      geom_text(aes(label = fmt(hodnota, 1)), vjust = -0.4) +
      scale_fill_manual(values = c(COL[["D"]], COL[["A"]])) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
      labs(title = paste0("Realizovaná heritabilita = ", fmt(r$h2, 3)), x = NULL, y = "Rozdíl průměrů") +
      base_theme + theme(legend.position = "none")
  })

  output$rr_interp <- renderUI({
    r <- rr()
    txt <- if (is.na(r$h2) || abs(r$S) < 1e-12) {
      "Selekční diferenciál je nulový, realizovanou heritabilitu nelze spočítat."
    } else if (r$h2 < 0 || r$h2 > 1) {
      "Hodnota leží mimo interval 0–1. Skutečná heritabilita v něm leží vždy; odhad z jednoho pokusu však může vlivem výběrové chyby, driftu nebo změny prostředí mezi generacemi interval opustit."
    } else {
      paste0("Potomci vybraných rodičů získali ", fmt(100 * r$h2, 0), " % rozdílu, o který se rodiče lišili od populace. ",
             "Jde o přímé měření heritability z odpovědi na selekci (platí pro dané prostředí a populaci).")
    }
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt,
                                        " Výchozí hodnoty odpovídají příkladu z textu (500 → 600 → 530, <i>h</i>² = 0,30).")))
  })

  # =================================================================
  # 3A. PODOBNOST PŘÍBUZNÝCH
  # =================================================================
  rel <- reactive({
    rel_expect(nz(input$rel_VA), nz(input$rel_VD), nz(input$rel_VEC), nz(input$rel_VE))
  })

  output$rel_boxes <- renderUI({
    r <- rel()
    tagList(vbox(Vs("P"), fmt(attr(r, "VP"), 2), COL["P"]),
            vbox("pravdivé <i>h</i>²", fmt(attr(r, "h2"), 3), COL["A"]),
            vbox("<i>r</i><sub>MZ</sub>", fmt(attr(r, "rMZ"), 3), COL["G"]),
            vbox("<i>r</i><sub>DZ</sub>", fmt(attr(r, "rDZ"), 3), COL["D"]))
  })

  output$rel_table <- renderTable({
    r <- rel(); h2 <- attr(r, "h2")
    data.frame(`Příbuzenský vztah` = c("Rodič–potomek (regrese na střední rodič)", "Polosourozenci (4<i>t</i>)",
                                       "Vlastní sourozenci (2<i>t</i>)",
                                       "Dvojčata MZ/DZ (Falconer: 2(<i>r</i><sub>MZ</sub> − <i>r</i><sub>DZ</sub>))"),
               `Kovariance` = fmt(r$kov, 2),
               `Korelace / regrese` = fmt(r$koef, 3),
               `Odhad h²` = fmt(r$odhad, 3),
               `Vychýlení (odhad − h²)` = fmt(r$odhad - h2, 3),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lcccc", sanitize.text.function = function(x) x)

  output$rel_plot <- renderPlot({
    r <- rel(); h2 <- attr(r, "h2")
    df <- data.frame(metoda = factor(r$metoda, levels = rev(r$metoda)), odhad = r$odhad)
    ggplot(df, aes(odhad, metoda)) +
      geom_vline(xintercept = h2, colour = COL["D"], linetype = "dashed", linewidth = 1) +
      geom_segment(aes(x = h2, xend = odhad, y = metoda, yend = metoda), colour = "grey60") +
      geom_point(size = 4, colour = COL["A"]) +
      coord_cartesian(xlim = c(min(0, df$odhad, h2), max(1, df$odhad, h2))) +
      labs(title = "Odhad h² z různých příbuzenských vztahů", subtitle = "čárkovaně pravdivá hodnota h²",
           x = "Odhad h²", y = NULL) +
      theme_minimal(base_size = 12)
  })

  output$rel_interp <- renderUI({
    VD <- nz(input$rel_VD); VEC <- nz(input$rel_VEC)
    txt <- if (VD < 1e-9 && VEC < 1e-9) {
      "Bez dominance a společného prostředí dávají všechny metody pravdivou hodnotu <i>h</i>². Zkuste zadat nenulové <i>V</i><sub>D</sub> nebo <i>V</i><sub>EC</sub>."
    } else {
      paste0("Odhady z <b>rodič–potomek</b> a z <b>polosourozenců</b> zůstávají nevychýlené (dominance se v kovarianci neobjeví a polosourozenci ani rodiče a potomci ",
             "v tomto modelu nesdílejí prostředí), kdežto odhady z <b>vlastních sourozenců</b> a z <b>dvojčat</b> jsou nadhodnocené: ",
             "dominance a společné prostředí se do podobnosti sourozenců promítají. Proto bývá odhad z polosourozenců považován za nejspolehlivější.")
    }
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  # =================================================================
  # 3B. DVOJČATA
  # =================================================================
  tw <- reactive(twin_ace(input$tw_mz, input$tw_dz))

  output$tw_boxes <- renderUI({
    x <- tw()
    tagList(vbox("<i>h</i>² (aditivní genetika)", fmt(x["h2"], 3), COL["A"]),
            vbox("<i>c</i>² (společné prostředí)", fmt(x["c2"], 3), COL["GE"]),
            vbox("<i>e</i>² (unikátní prostředí)", fmt(x["e2"], 3), COL["E"]),
            vbox("součet", fmt(sum(x), 3), "#444444"))
  })

  output$tw_plot <- renderPlot({
    x <- tw()
    df <- data.frame(Slozka = factor(c("h² (A)", "c² (C)", "e² (E)"), levels = c("h² (A)", "c² (C)", "e² (E)")),
                     hodnota = as.numeric(x))
    ggplot(df, aes(Slozka, hodnota, fill = Slozka)) +
      geom_col(width = 0.55) + geom_hline(yintercept = 0) +
      geom_text(aes(label = fmt(hodnota, 2)), vjust = ifelse(df$hodnota >= 0, -0.4, 1.4)) +
      scale_fill_manual(values = c(COL[["A"]], COL[["GE"]], COL[["E"]])) +
      scale_y_continuous(expand = expansion(mult = c(0.12, 0.15))) +
      labs(title = "ACE model: rozklad fenotypové variance", x = NULL, y = expression("Podíl na " * V[P])) +
      base_theme + theme(legend.position = "none")
  })

  output$tw_interp <- renderUI({
    x <- tw()
    warn <- c()
    if (x["c2"] < 0) warn <- c(warn, "Záporné <i>c</i>² není možné; signalizuje dominanci nebo epistázi (<i>r</i><sub>MZ</sub> &gt; 2<i>r</i><sub>DZ</sub>) či porušení předpokladů.")
    if (x["h2"] < 0) warn <- c(warn, "Záporná <i>h</i>² (<i>r</i><sub>MZ</sub> &lt; <i>r</i><sub>DZ</sub>) je nesmyslná a ukazuje na výběrovou chybu.")
    if (x["h2"] > 1) warn <- c(warn, "Odhad <i>h</i>² &gt; 1 je výsledkem výběrové chyby nebo porušení předpokladů.")
    txt <- paste0("Falconerova rovnice předpokládá <b>žádnou dominanci ani epistázi</b> a <b>stejně podobné prostředí</b> MZ i DZ dvojčat (equal environments assumption). ",
                  "Při jejich porušení je <i>h</i>² nadhodnocena. Výchozí hodnoty odpovídají příkladu z textu (0,85 a 0,50 → 0,70; 0,15; 0,15).")
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", paste(c(warn, txt), collapse = " "))))
  })

  # =================================================================
  # 4A. SIRE MODEL
  # =================================================================
  sr_one <- reactive({
    input$sr_go
    set.seed(seed_int(input$sr_seed, 1, 17 * nz(input$sr_go, 0)))
    sire_one(input$sr_s, input$sr_k, input$sr_h2, isTRUE(input$sr_unbal))
  })

  output$sr_anova <- renderTable({
    x <- sr_one()
    data.frame(`Zdroj proměnlivosti` = c("Mezi skupinami (otci)", "Uvnitř skupin", "Celkem"),
               SS = fmt(c(x$SSa, x$SSe, x$SSa + x$SSe), 2),
               `df` = c(x$dfa, x$dfe, x$dfa + x$dfe),
               MS = c(fmt(x$MSa, 3), fmt(x$MSe, 3), ""),
               `Složení MS` = c("σ²<sub>e</sub> + <i>n</i><sub>0</sub>σ²<sub>s</sub>", "σ²<sub>e</sub>", ""),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrrrl", sanitize.text.function = function(x) x)

  output$sr_boxes <- renderUI({
    x <- sr_one()
    tagList(
      vbox("<i>n</i><sub>0</sub>", fmt(x$n0, 2), "#444444"),
      vbox("σ²<sub>s</sub> = (MS<sub>a</sub> − MS<sub>e</sub>)/<i>n</i><sub>0</sub>", fmt(x$s2s, 4), COL["A"]),
      vbox("σ²<sub>e</sub> = MS<sub>e</sub>", fmt(x$s2e, 4), COL["E"]),
      vbox("<i>t</i> = σ²<sub>s</sub>/(σ²<sub>s</sub> + σ²<sub>e</sub>)", fmt(x$t, 4), COL["G"]),
      vbox("odhad <i>h</i>² = 4<i>t</i>", fmt(x$h2, 3), COL["D"]),
      vbox("SE(<i>h</i>²)", fmt(x$se, 3), COL["GE"]),
      vbox("95% interval", paste0(fmt(x$h2 - 1.96 * x$se, 2), " až ", fmt(x$h2 + 1.96 * x$se, 2)), "#444444"),
      vbox("pravdivé <i>h</i>²", fmt(input$sr_h2, 2), COL["A"])
    )
  })

  sr_rep_res <- eventReactive(input$sr_rep, {
    h2 <- input$sr_h2; unb <- isTRUE(input$sr_unbal)
    withProgress(message = "Opakuji pokusy...", value = 0, {
      set.seed(seed_int(input$sr_seed, 1000))
      a <- vapply(seq_len(1000), function(i) { if (i %% 100 == 0) setProgress(i / 2000); sire_one(input$sr_s, input$sr_k, h2, unb)$h2 }, numeric(1))
      b <- vapply(seq_len(1000), function(i) { if (i %% 100 == 0) setProgress(0.5 + i / 2000); sire_one(input$sr_s2, input$sr_k2, h2, unb)$h2 }, numeric(1))
    })
    list(a = a, b = b, la = paste0(input$sr_s, " otců × ", input$sr_k), lb = paste0(input$sr_s2, " otců × ", input$sr_k2),
         sa = input$sr_s, ka = input$sr_k, sb = input$sr_s2, kb = input$sr_k2, h2 = h2)
  })

  output$sr_hist <- renderPlot({
    r <- sr_rep_res()
    df <- data.frame(h2 = c(r$a, r$b), Design = factor(rep(c(r$la, r$lb), each = 1000), levels = c(r$la, r$lb)))
    ggplot(df, aes(h2)) +
      geom_histogram(bins = 40, fill = COL["G"], colour = "white") +
      geom_vline(xintercept = r$h2, colour = COL["D"], linewidth = 1.1, linetype = "dashed") +
      facet_wrap(~Design) +
      labs(title = "Odhady h² z ANOVA při 1000 opakováních", subtitle = "čárkovaně pravdivé h²",
           x = "Odhad h²", y = "Počet pokusů") +
      theme_minimal(base_size = 13)
  })

  output$sr_rep_table <- renderTable({
    r <- sr_rep_res()
    f <- function(x, s, k) c(fmt(mean(x), 3), fmt(sd(x), 3), fmt(se_h2_fun(r$h2, k, s), 3),
                             paste0(fmt(100 * mean(x < 0), 1), " %"), paste0(fmt(100 * mean(x > 1), 1), " %"))
    a <- f(r$a, r$sa, r$ka); b <- f(r$b, r$sb, r$kb)
    data.frame(Design = c(r$la, r$lb), `Průměr odhadů` = c(a[1], b[1]), `Sm. odchylka odhadů` = c(a[2], b[2]),
               `SE podle vzorce` = c(a[3], b[3]), `Odhady < 0` = c(a[4], b[4]), `Odhady > 1` = c(a[5], b[5]),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lccccc")

  output$sr_se_grid <- renderTable({
    h2 <- input$sr_h2
    ss <- c(10, 20, 50, 100, 200); ks <- c(5, 10, 30)
    m <- sapply(ks, function(k) sapply(ss, function(s) se_h2_fun(h2, k, s)))
    out <- data.frame(`Počet otců` = ss, fmt(m[, 1], 3), fmt(m[, 2], 3), fmt(m[, 3], 3), check.names = FALSE, stringsAsFactors = FALSE)
    names(out) <- c("Počet otců", paste0("SE při ", ks, " potomcích na otce"))
    out
  }, striped = TRUE, bordered = TRUE, align = "rccc")

  output$sc_out <- renderUI({
    req(input$sc_s, input$sc_k)
    x <- sire_from_ms(nz(input$sc_MSa), nz(input$sc_MSe), input$sc_s, input$sc_k)
    tagList(
      vbox("σ²<sub>s</sub>", fmt(x$s2s, 3), COL["A"]), vbox("σ²<sub>e</sub>", fmt(x$s2e, 3), COL["E"]),
      vbox(Vs("P"), fmt(x$VP, 3), COL["P"]), vbox("<i>t</i>", fmt(x$t, 4), COL["G"]),
      vbox("<i>h</i>² = 4<i>t</i>", fmt(x$h2, 3), COL["D"]), vbox("SE(<i>h</i>²)", fmt(x$se, 3), COL["GE"]),
      if (nz(input$sc_MSa) < nz(input$sc_MSe))
        div(class = "note-box", "MS mezi skupinami je menší než MS uvnitř skupin: odhad složky variance mezi otci vychází záporný (viz simulace).")
    )
  })

  output$sr_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Odhad <i>h</i>² z ANOVA je nevychýlený (průměr odhadů se blíží pravdivé hodnotě), ale při malém počtu otců je jeho rozptyl obrovský: ",
      "jednotlivé odhady vycházejí záporné nebo větší než 1, protože složka variance je rozdílem průměrných čtverců. ",
      "Směrodatná chyba klesá především s počtem <b>otců</b>, méně s počtem potomků na otce, a proto je lepší mít více otců a méně potomků. ",
      "Pro spolehlivý odhad bývají nutné desítky až stovky otců. U nevyváženého designu se používá efektivní velikost skupiny <i>n</i><sub>0</sub>.")))
  })

  # =================================================================
  # 4B. HIERARCHICKÝ DESIGN
  # =================================================================
  hr_truth <- reactive({
    VA <- nz(input$hr_VA); VD <- nz(input$hr_VD); VEC <- nz(input$hr_VEC); VE <- nz(input$hr_VE)
    VP <- VA + VD + VEC + VE
    list(VA = VA, VD = VD, VEC = VEC, VE = VE, VP = VP, h2 = VA / VP,
         e_s = VA / VP, e_d = (VA + VD + 4 * VEC) / VP, e_sd = (VA + VD / 2 + 2 * VEC) / VP)
  })

  output$hr_true <- renderUI({
    t <- hr_truth()
    tagList(vbox(Vs("P"), fmt(t$VP, 2), COL["P"]), vbox("pravdivé <i>h</i>²", fmt(t$h2, 3), COL["A"]),
            vbox("očekávané <i>h</i>²<sub>s</sub> (otci)", fmt(t$e_s, 3), COL["G"]),
            vbox("očekávané <i>h</i>²<sub>d</sub> (matky)", fmt(t$e_d, 3), COL["D"]),
            vbox("očekávané <i>h</i>²<sub>s+d</sub>", fmt(t$e_sd, 3), COL["GE"]))
  })

  hr_run <- reactive({
    input$hr_go
    set.seed(seed_int(input$hr_seed, 1, 29 * nz(input$hr_go, 0)))
    t <- hr_truth()
    hier_one(input$hr_p, input$hr_d, input$hr_k, t$VA, t$VD, t$VEC, t$VE)
  })

  output$hr_anova <- renderTable({
    x <- hr_run(); k <- input$hr_k; d <- input$hr_d
    MS <- c(x[["SSa"]] / x[["dfa"]], x[["SSb"]] / x[["dfb"]], x[["SSe"]] / x[["dfe"]])
    data.frame(`Zdroj proměnlivosti` = c("Mezi otci", "Mezi matkami uvnitř otců", "Mezi potomky uvnitř matek", "Celkem"),
               SS = fmt(c(x[["SSa"]], x[["SSb"]], x[["SSe"]], x[["SSa"]] + x[["SSb"]] + x[["SSe"]]), 2),
               df = c(x[["dfa"]], x[["dfb"]], x[["dfe"]], x[["dfa"]] + x[["dfb"]] + x[["dfe"]]),
               MS = c(fmt(MS, 3), ""),
               `Složení MS` = c("σ²<sub>e</sub> + <i>n</i><sub>1</sub>σ²<sub>d</sub> + <i>n</i><sub>3</sub>σ²<sub>s</sub>",
                                "σ²<sub>e</sub> + <i>n</i><sub>1</sub>σ²<sub>d</sub>", "σ²<sub>e</sub>", ""),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrrrl", sanitize.text.function = function(x) x)

  output$hr_est <- renderTable({
    x <- hr_run(); e <- hier_est(x, input$hr_k, input$hr_d, input$hr_p); t <- hr_truth()
    data.frame(Odhad = c("<i>h</i>²<sub>s</sub> = 4σ²<sub>s</sub> / <i>V</i><sub>P</sub> (z otců)",
                         "<i>h</i>²<sub>d</sub> = 4σ²<sub>d</sub> / <i>V</i><sub>P</sub> (z matek)",
                         "<i>h</i>²<sub>s+d</sub> = 2(σ²<sub>s</sub> + σ²<sub>d</sub>) / <i>V</i><sub>P</sub> (kombinovaný)"),
               `Z tohoto pokusu` = fmt(c(e$h2_s, e$h2_d, e$h2_sd), 3),
               `Očekávaná hodnota odhadu` = fmt(c(t$e_s, t$e_d, t$e_sd), 3),
               `Pravdivé h²` = fmt(rep(t$h2, 3), 3),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lccc", sanitize.text.function = function(x) x)

  hr_rep_res <- eventReactive(input$hr_rep, {
    t <- hr_truth(); p <- input$hr_p; d <- input$hr_d; k <- input$hr_k
    withProgress(message = "Opakuji pokusy...", value = 0, {
      set.seed(seed_int(input$hr_seed, 1000))
      out <- matrix(NA_real_, 500, 3)
      for (i in 1:500) {
        e <- hier_est(hier_one(p, d, k, t$VA, t$VD, t$VEC, t$VE), k, d, p)
        out[i, ] <- c(e$h2_s, e$h2_d, e$h2_sd)
        if (i %% 50 == 0) setProgress(i / 500)
      }
    })
    out
  })

  # popisky odhadů: plotmath pro grafy a HTML pro tabulky (dolní indexy)
  hr_labels      <- c("h[s]^2~'(otci)'", "h[d]^2~'(matky)'", "h[s+d]^2~'(kombinovaný)'")
  hr_labels_html <- c("<i>h</i>²<sub>s</sub> (otci)", "<i>h</i>²<sub>d</sub> (matky)", "<i>h</i>²<sub>s+d</sub> (kombinovaný)")

  output$hr_hist <- renderPlot({
    out <- hr_rep_res(); t <- hr_truth()
    df <- data.frame(h2 = as.vector(out), Odhad = factor(rep(hr_labels, each = nrow(out)), levels = hr_labels))
    ex <- data.frame(Odhad = factor(hr_labels, levels = hr_labels), e = c(t$e_s, t$e_d, t$e_sd))
    ggplot(df, aes(h2)) +
      geom_histogram(bins = 35, fill = COL["G"], colour = "white") +
      geom_vline(xintercept = t$h2, colour = COL["D"], linewidth = 1.1, linetype = "dashed") +
      geom_vline(data = ex, aes(xintercept = e), colour = "black", linewidth = 0.8, linetype = "dotted") +
      facet_wrap(~Odhad, ncol = 3, labeller = label_parsed) +
      labs(title = "Odhady h² při 500 opakováních",
           subtitle = "čárkovaně pravdivé h², tečkovaně očekávaná hodnota odhadu",
           x = "Odhad h²", y = "Počet pokusů") +
      theme_minimal(base_size = 12)
  })

  output$hr_rep_table <- renderTable({
    out <- hr_rep_res(); t <- hr_truth()
    data.frame(Odhad = hr_labels_html, `Průměr odhadů` = fmt(colMeans(out), 3),
               `Sm. odchylka odhadů` = fmt(apply(out, 2, sd), 3),
               `Očekávaná hodnota` = fmt(c(t$e_s, t$e_d, t$e_sd), 3),
               `Pravdivé h²` = fmt(rep(t$h2, 3), 3),
               `Mimo interval 0–1` = paste0(fmt(100 * colMeans(out < 0 | out > 1), 1), " %"),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lccccc", sanitize.text.function = function(x) x)

  output$hc_out <- renderUI({
    req(input$hc_n1, input$hc_n3)
    x <- hier_from_ms(nz(input$hc_MSa), nz(input$hc_MSb), nz(input$hc_MSe), input$hc_n1, input$hc_n3)
    tagList(
      vbox("σ²<sub>s</sub> (otci)", fmt(x$sig_s, 3), COL["A"]), vbox("σ²<sub>d</sub> (matky)", fmt(x$sig_d, 3), COL["D"]),
      vbox("σ²<sub>e</sub>", fmt(x$sig_e, 3), COL["E"]), vbox(Vs("P"), fmt(x$VP, 3), COL["P"]),
      vbox("<i>h</i>²<sub>s</sub>", fmt(x$h2_s, 3), COL["G"]), vbox("<i>h</i>²<sub>d</sub>", fmt(x$h2_d, 3), COL["D"]),
      vbox("<i>h</i>²<sub>s+d</sub>", fmt(x$h2_sd, 3), COL["GE"])
    )
  })

  output$hr_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Složka mezi otci je σ²<sub>s</sub> = ¼", Vs("A"), ", ale složka mezi matkami σ²<sub>d</sub> = ¼", Vs("A"), " + ¼", Vs("D"), " + ", Vs("EC"),
      " není čistě genetická. Proto je odhad z <b>otců</b> nejspolehlivější a odhad z <b>matek</b> (a kombinovaný) je při dominanci nebo společném prostředí vrhu nadhodnocený. ",
      "Zkuste zadat nenulové <i>V</i><sub>D</sub> a <i>V</i><sub>EC</sub> a sledovat, jak se průměry odhadů z matek vzdalují od pravdivé hodnoty, zatímco odhad z otců zůstává správný. ",
      "Výchozí hodnoty kalkulačky odpovídají příkladu z textu (MS<sub>a</sub> = 50, MS<sub>b</sub> = 26, MS<sub>e</sub> = 20 → 0,34; 0,26; 0,30).")))
  })

  # =================================================================
  # 5A. GENETICKÉ KORELACE
  # =================================================================
  gcr <- reactive({
    d <- rP_decomp(input$gc_hx, input$gc_hy, input$gc_rA, input$gc_rE)
    i <- sel_i(input$gc_p)
    list(d = d, i = i, CR = corr_resp(i, input$gc_hx, input$gc_hy, input$gc_rA, nz(input$gc_sdPy, 1)))
  })

  output$gc_boxes <- renderUI({
    g <- gcr()
    tagList(vbox("genetická složka <i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub>", fmt(g$d["gen"], 3), COL["A"]),
            vbox("prostředová složka <i>e</i><sub>x</sub><i>e</i><sub>y</sub><i>r</i><sub>E</sub>", fmt(g$d["env"], 3), COL["E"]),
            vbox("fenotypová korelace <i>r</i><sub>P</sub>", fmt(g$d["rP"], 3), COL["P"]),
            vbox("intenzita selekce <i>i</i>", fmt(g$i, 3), "#444444"),
            vbox("korelovaná odpověď <i>CR</i><sub>y</sub>", fmt(g$CR, 3), COL["D"]))
  })

  output$gc_bars <- renderPlot({
    g <- gcr()
    lv <- c("Genetická složka", "Prostředová složka", "Fenotypová korelace")
    df <- data.frame(Slozka = factor(lv, levels = lv), hodnota = as.numeric(c(g$d["gen"], g$d["env"], g$d["rP"])))
    ggplot(df, aes(Slozka, hodnota, fill = Slozka)) +
      geom_hline(yintercept = 0) + geom_col(width = 0.55) +
      geom_text(aes(label = fmt(hodnota, 3)), vjust = ifelse(df$hodnota >= 0, -0.4, 1.4)) +
      scale_fill_manual(values = c(COL[["A"]], COL[["E"]], COL[["P"]])) +
      scale_y_continuous(expand = expansion(mult = c(0.15, 0.15))) +
      labs(title = "Rozklad fenotypové korelace", x = NULL, y = "Korelace") +
      base_theme + theme(legend.position = "none", axis.text.x = element_text(size = 9))
  })

  output$gc_curve <- renderPlot({
    rA <- input$gc_rA; rE <- input$gc_rE
    h <- seq(0.02, 0.98, length.out = 100)
    df <- data.frame(h2 = h, gen = h * rA, env = (1 - h) * rE, rP = h * rA + (1 - h) * rE)
    long <- data.frame(h2 = rep(h, 3), r = c(df$gen, df$env, df$rP),
                       Slozka = factor(rep(c("gen", "env", "rP"), each = length(h)), levels = c("gen", "env", "rP")))
    ggplot(long, aes(h2, r, colour = Slozka, linetype = Slozka)) +
      geom_hline(yintercept = 0, colour = "grey50") +
      geom_line(linewidth = 1.1) +
      scale_colour_manual(values = c(COL[["A"]], COL[["E"]], COL[["P"]]), breaks = c("gen", "env", "rP"),
                          labels = expression("genetická složka", "prostředová složka", r[P])) +
      scale_linetype_manual(values = c("dashed", "dotted", "solid"), breaks = c("gen", "env", "rP"),
                            labels = expression("genetická složka", "prostředová složka", r[P])) +
      labs(title = expression(r[P] * " v závislosti na heritabilitě (obě stejné)"), x = expression("h² obou znaků"),
           y = "Korelace", colour = NULL, linetype = NULL) +
      base_theme
  })

  output$gc_interp <- renderUI({
    g <- gcr()
    txt <- paste0("Fenotypová korelace je vážený součet genetické korelace (váha ", fmt(sqrt(input$gc_hx * input$gc_hy), 3),
                  ") a prostředové korelace (váha ", fmt(sqrt((1 - input$gc_hx) * (1 - input$gc_hy)), 3), "). ")
    if (sign(g$d["rP"]) != sign(input$gc_rA) && abs(input$gc_rA) > 0.05) {
      txt <- paste0(txt, "<b>Pozor:</b> znaménko <i>r</i><sub>P</sub> je opačné než znaménko <i>r</i><sub>A</sub>: sledování fenotypové korelace by vedlo k chybnému závěru o genetické povaze vztahu. ")
    } else {
      txt <- paste0(txt, "U znaků s nízkou heritabilitou má větší váhu prostředová korelace, takže <i>r</i><sub>P</sub> může genetický vztah zakrýt; zkuste snížit obě heritability. ")
    }
    txt <- paste0(txt, "Při selekci na znak x (horních ", fmt(100 * input$gc_p, 0), " %) se znak y změní o <i>CR</i><sub>y</sub> = ", fmt(g$CR, 3),
                  " jednotek za generaci; znaménko určuje <i>r</i><sub>A</sub>. Záporná <i>r</i><sub>A</sub> mezi užitkovostí a plodností u dojnic je důvodem, ",
                  "proč se plodnost zahrnuje do selekčního indexu. Odhad <i>r</i><sub>A</sub> vyžaduje podstatně více dat než odhad <i>h</i>².")
    div(class = "note-box", HTML(paste0("<b>Interpretace:</b> ", txt)))
  })

  # =================================================================
  # 5B. OVĚŘENÍ SIMULACÍ
  # =================================================================
  gs <- reactive({
    input$gs_go
    set.seed(seed_int(input$gs_seed, 1, 13 * nz(input$gs_go, 0)))
    sim_corr(input$gs_N, input$gc_hx, input$gc_hy, input$gc_rA, input$gc_rE, nz(input$gc_sdPy, 1), input$gc_p)
  })

  output$gs_boxes <- renderUI({
    s <- gs(); g <- gcr()
    tagList(vbox("<i>CR</i><sub>y</sub> – simulace", fmt(s$CR_obs, 3), COL["D"]),
            vbox("<i>CR</i><sub>y</sub> – teorie", fmt(g$CR, 3), COL["A"]),
            vbox("<i>r</i><sub>P</sub> – simulace", fmt(cor(s$df$Px, s$df$Py), 3), COL["P"]),
            vbox("<i>r</i><sub>P</sub> – teorie", fmt(g$d["rP"], 3), COL["G"]))
  })

  output$gs_scatterP <- renderPlot({
    s <- gs(); df <- s$df
    if (nrow(df) > 3000) df <- df[sample.int(nrow(df), 3000), ]
    ggplot(df, aes(Px, Py, colour = sel)) +
      geom_point(alpha = 0.45) +
      scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = COL[["D"]]), labels = c("nevybraní", "vybraní podle x")) +
      labs(title = "Fenotypy obou znaků", x = "Fenotyp x (standardizovaný)", y = "Fenotyp y", colour = NULL) +
      base_theme
  })

  output$gs_scatterA <- renderPlot({
    s <- gs(); df <- s$df
    if (nrow(df) > 3000) df <- df[sample.int(nrow(df), 3000), ]
    ggplot(df, aes(Ax, Ay * nz(input$gc_sdPy, 1), colour = sel)) +
      geom_point(alpha = 0.45) +
      scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = COL[["D"]]), labels = c("nevybraní", "vybraní podle x")) +
      labs(title = "Plemenné hodnoty obou znaků", x = "Plemenná hodnota x", y = "Plemenná hodnota y", colour = NULL) +
      base_theme
  })

  output$gs_table <- renderTable({
    s <- gs(); g <- gcr()
    data.frame(Veličina = c("Genetická korelace <i>r</i><sub>A</sub>", "Fenotypová korelace <i>r</i><sub>P</sub>",
                            "Selekční diferenciál znaku x (v σ<sub>Px</sub>)", "Korelovaná odpověď <i>CR</i><sub>y</sub>"),
               Teorie = c(fmt(input$gc_rA, 3), fmt(g$d["rP"], 3), fmt(g$i, 3), fmt(g$CR, 3)),
               Simulace = c(fmt(cor(s$df$Ax, s$df$Ay), 3), fmt(cor(s$df$Px, s$df$Py), 3), fmt(s$S_x, 3), fmt(s$CR_obs, 3)),
               stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lrr", sanitize.text.function = function(x) x)

  output$gs_interp <- renderUI({
    div(class = "note-box", HTML(paste0(
      "<b>Interpretace:</b> Selekcí na fenotyp znaku x se mění i průměrná plemenná hodnota znaku y, ačkoli na něj nebylo selektováno. ",
      "Simulovaná odpověď se s rostoucím počtem zvířat blíží teoretické hodnotě <i>CR</i><sub>y</sub> = <i>i</i><sub>x</sub><i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub>σ<sub>Py</sub>. ",
      "Směr odpovědi určuje znaménko genetické korelace, nikoli fenotypové: při <i>r</i><sub>A</sub> a <i>r</i><sub>P</sub> opačných znamének může fenotypový graf (vlevo) ",
      "naznačovat opačný vztah, než jaký skutečně nastane.")))
  })

  # =================================================================
  # 6. PŘEHLED
  # =================================================================
  output$ref_table <- renderTable({
    data.frame(
      Pojem = c("Fenotypová variance", "Heritabilita (široký smysl)", "Heritabilita (úzký smysl)",
                "Šlechtitelská rovnice", "Intenzita selekce (horní podíl p)", "Genetický pokrok za rok",
                "Realizovaná heritabilita", "Rodič–potomek", "Polosourozenci", "Dvojčata (Falconer, ACE)",
                "Sire model", "Efektivní velikost skupiny", "Směrodatná chyba h² (přibl.)",
                "Hierarchický design", "Fenotypová korelace", "Korelovaná odpověď"),
      Vzorec = c("<i>V</i><sub>P</sub> = <i>V</i><sub>A</sub> + <i>V</i><sub>D</sub> + <i>V</i><sub>I</sub> + <i>V</i><sub>E</sub>",
                 "<i>H</i>² = <i>V</i><sub>G</sub> / <i>V</i><sub>P</sub>", "<i>h</i>² = <i>V</i><sub>A</sub> / <i>V</i><sub>P</sub>",
                 "<i>R</i> = <i>h</i>² <i>S</i>, &nbsp;<i>S</i> = <i>i</i> σ<sub>P</sub>",
                 "<i>i</i> = φ(<i>z</i>) / <i>p</i>, &nbsp;<i>z</i> = Φ⁻¹(1 − <i>p</i>)",
                 "Δ<i>G</i> = <i>i</i> <i>r</i><sub>IA</sub> σ<sub>A</sub> / <i>L</i>",
                 "<i>h</i>² = <i>R</i> / <i>S</i>", "<i>b</i>(střední rodič) = <i>h</i>², &nbsp;<i>b</i>(jeden rodič) = <i>h</i>²/2",
                 "<i>t</i> = ¼ <i>h</i>², &nbsp;<i>h</i>² = 4<i>t</i>",
                 "<i>h</i>² = 2(<i>r</i><sub>MZ</sub> − <i>r</i><sub>DZ</sub>), &nbsp;<i>c</i>² = 2<i>r</i><sub>DZ</sub> − <i>r</i><sub>MZ</sub>, &nbsp;<i>e</i>² = 1 − <i>r</i><sub>MZ</sub>",
                 "σ²<sub>s</sub> = (MS<sub>a</sub> − MS<sub>e</sub>)/<i>n</i><sub>0</sub>, &nbsp;<i>h</i>² = 4σ²<sub>s</sub> / <i>V</i><sub>P</sub>",
                 "<i>n</i><sub>0</sub> = (<i>n</i> − Σ<i>n</i><sub>j</sub>²/<i>n</i>) / (<i>s</i> − 1)",
                 "<i>SE</i>(<i>t</i>) ≈ √[2(1−<i>t</i>)²(1+(<i>k</i>−1)<i>t</i>)² / (<i>k</i>(<i>k</i>−1)(<i>s</i>−1))], &nbsp;<i>SE</i>(<i>h</i>²) = 4 <i>SE</i>(<i>t</i>)",
                 "σ²<sub>d</sub> = (MS<sub>b</sub> − MS<sub>e</sub>)/<i>n</i><sub>1</sub>, &nbsp;σ²<sub>s</sub> = (MS<sub>a</sub> − MS<sub>b</sub>)/<i>n</i><sub>3</sub>; &nbsp;<i>h</i>²<sub>s</sub> = 4σ²<sub>s</sub>/<i>V</i><sub>P</sub>, &nbsp;<i>h</i>²<sub>d</sub> = 4σ²<sub>d</sub>/<i>V</i><sub>P</sub>, &nbsp;<i>h</i>²<sub>s+d</sub> = 2(σ²<sub>s</sub> + σ²<sub>d</sub>)/<i>V</i><sub>P</sub>",
                 "<i>r</i><sub>P</sub> = <i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub> + <i>e</i><sub>x</sub><i>e</i><sub>y</sub><i>r</i><sub>E</sub>",
                 "<i>CR</i><sub>y</sub> = <i>i</i><sub>x</sub><i>h</i><sub>x</sub><i>h</i><sub>y</sub><i>r</i><sub>A</sub>σ<sub>Py</sub>"),
      stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "ll", sanitize.text.function = function(x) x)

  output$ref_h2 <- renderTable({
    data.frame(`Skupina znaků` = c("Morfologie, složení těla", "Růst a produkce", "Reprodukce a zdatnost"),
               `Příklady` = c("výška, hřbetní tuk, tuk a bílkoviny v mléce", "denní přírůstek, mléčná užitkovost, snáška",
                            "velikost vrhu, plodnost, dlouhověkost, odolnost"),
               `Typická h²` = c("vysoká (cca 0,4–0,6 a více)", "střední (cca 0,2–0,4)", "nízká (cca 0,02–0,15)"),
               check.names = FALSE, stringsAsFactors = FALSE)
  }, striped = TRUE, bordered = TRUE, align = "lll")
}

shinyApp(ui, server)
