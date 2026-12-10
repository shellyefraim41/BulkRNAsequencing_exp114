# Aptos font for PDF figures (user preference, 2026-12-06: "my preferred font is Aptos", all work).
# Aptos is not installed on the analysis server, so R cannot draw or embed it. Instead this registers a PDF font family
# "Aptos" that uses Helvetica's character widths but names the fonts Aptos / Aptos-Bold / Aptos-Italic /
# Aptos-BoldItalic (the PostScript names of Microsoft's Aptos). The fonts are not embedded, so on a computer with Aptos
# (Office 365) the PDF opens in Aptos and the text stays editable in Illustrator. Spacing is set with Helvetica widths,
# so letters may sit slightly differently; elsewhere viewers substitute a similar sans font.
# PNGs cannot use this trick and are drawn in Arial.
# Usage: source("scripts/common/aptos_font.R"); pdf(file, width, height, family = "Aptos")   (base pdf(), not cairo_pdf)
local({
  src <- file.path(R.home("library"), "grDevices", "afm")
  dst <- file.path(tempdir(), "aptos_afm"); dir.create(dst, showWarnings = FALSE)
  map <- c("Helvetica" = "Aptos", "Helvetica-Bold" = "Aptos-Bold",
           "Helvetica-Oblique" = "Aptos-Italic", "Helvetica-BoldOblique" = "Aptos-BoldItalic")
  out <- character(0)
  for (h in names(map)) {
    x <- readLines(gzfile(file.path(src, paste0(h, ".afm.gz"))), warn = FALSE)
    x <- sub("^FontName .*", paste("FontName", map[[h]]), x)
    x <- sub("^FullName .*", paste("FullName", gsub("-", " ", map[[h]])), x)
    x <- sub("^FamilyName .*", "FamilyName Aptos", x)
    f <- file.path(dst, paste0(map[[h]], ".afm")); writeLines(x, f); out <- c(out, f)
  }
  if (!"Aptos" %in% names(grDevices::pdfFonts())) grDevices::pdfFonts(Aptos = grDevices::Type1Font("Aptos", out))
})
