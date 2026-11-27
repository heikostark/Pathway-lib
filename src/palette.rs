//! Ready-made colour palettes for the entity kinds and reactions. They imitate the look of
//! well-known tools (approximately – they are not official colour specifications).
//! Colours are plain `[r, g, b]` triples so that any GUI toolkit can use them.

use crate::EntityKind;

/// An sRGB colour.
pub type Rgb = [u8; 3];

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub enum Palette {
    /// Strongly different hues for every kind (default).
    #[default]
    Distinct,
    /// White compounds, pale-green boxes – like the KEGG pathway maps.
    Kegg,
    /// Pastel species colours as in SBML editors such as CellDesigner.
    Sbml,
    /// WikiPathways: white boxes, blue metabolite outlines.
    WikiPathways,
    /// Escher / COBRA flux maps: orange metabolites, blue-grey reactions.
    Escher,
    /// Okabe–Ito palette, safe for all kinds of colour blindness.
    ColourBlind,
    /// For black-and-white printing.
    Grayscale,
}

impl Palette {
    pub const ALL: [Palette; 7] = [Palette::Distinct, Palette::Kegg, Palette::Sbml, Palette::WikiPathways, Palette::Escher, Palette::ColourBlind, Palette::Grayscale];

    pub fn name(self) -> &'static str {
        match self {
            Palette::Distinct => "Distinct (default)",
            Palette::Kegg => "KEGG",
            Palette::Sbml => "SBML (CellDesigner style)",
            Palette::WikiPathways => "WikiPathways",
            Palette::Escher => "Escher / COBRA",
            Palette::ColourBlind => "Colour-blind safe (Okabe–Ito)",
            Palette::Grayscale => "Grayscale (print)",
        }
    }

    /// Short lower-case identifier (`"kegg"`, `"escher"`, …).
    pub fn key(self) -> &'static str {
        match self {
            Palette::Distinct => "distinct",
            Palette::Kegg => "kegg",
            Palette::Sbml => "sbml",
            Palette::WikiPathways => "wikipathways",
            Palette::Escher => "escher",
            Palette::ColourBlind => "colourblind",
            Palette::Grayscale => "grayscale",
        }
    }

    /// Find a palette by (part of) its key or name, case-insensitively.
    pub fn find(text: &str) -> Option<Palette> {
        let t = text.to_lowercase();
        Palette::ALL.into_iter().find(|p| p.key().contains(&t) || p.name().to_lowercase().contains(&t))
    }

    /// (fill, outline) of an entity kind.
    pub fn kind(self, k: EntityKind) -> (Rgb, Rgb) {
        let c = |r, g, b| [r, g, b];
        use EntityKind as K;
        match self {
            Palette::Distinct => match k {
                K::Compound => (c(120, 190, 245), c(20, 85, 150)),
                K::Gene => (c(110, 205, 140), c(20, 105, 55)),
                K::Rna => (c(90, 215, 215), c(10, 110, 115)),
                K::Protein => (c(195, 160, 240), c(85, 50, 150)),
                K::Enzyme => (c(250, 195, 70), c(160, 95, 0)),
                K::Complex => (c(245, 160, 200), c(150, 40, 100)),
                K::Group => (c(235, 225, 110), c(130, 120, 20)),
                K::Map => (c(215, 215, 215), [90, 90, 90]),
                K::Other => (c(225, 225, 225), [90, 90, 90]),
            },
            Palette::Kegg => match k {
                K::Compound => (c(255, 255, 255), c(0, 0, 0)),
                K::Gene | K::Enzyme | K::Rna => (c(191, 255, 191), c(0, 0, 0)),
                K::Protein | K::Complex => (c(191, 191, 255), c(0, 0, 0)),
                K::Group => (c(255, 255, 191), c(0, 0, 0)),
                K::Map | K::Other => (c(235, 235, 255), c(0, 0, 0)),
            },
            Palette::Sbml => match k {
                K::Compound => (c(204, 255, 204), c(60, 120, 60)),
                K::Gene => (c(255, 255, 204), c(130, 130, 40)),
                K::Rna => (c(255, 204, 204), c(150, 60, 60)),
                K::Protein | K::Enzyme => (c(204, 238, 255), c(40, 100, 150)),
                K::Complex => (c(238, 204, 255), c(100, 50, 140)),
                K::Group => (c(255, 238, 204), c(150, 110, 40)),
                K::Map | K::Other => (c(230, 230, 230), c(100, 100, 100)),
            },
            Palette::WikiPathways => match k {
                K::Compound => (c(255, 255, 255), c(0, 0, 255)),
                K::Gene | K::Protein | K::Enzyme => (c(255, 255, 255), c(0, 0, 0)),
                K::Rna => (c(255, 255, 255), c(0, 153, 0)),
                K::Complex | K::Group => (c(245, 245, 245), c(120, 120, 120)),
                K::Map | K::Other => (c(240, 240, 240), c(150, 150, 150)),
            },
            Palette::Escher => match k {
                K::Compound => (c(224, 134, 91), c(162, 69, 16)),
                K::Gene | K::Rna => (c(190, 215, 175), c(70, 110, 60)),
                K::Protein | K::Enzyme => (c(205, 215, 235), c(51, 78, 117)),
                K::Complex | K::Group => (c(230, 220, 200), c(120, 100, 70)),
                K::Map | K::Other => (c(225, 225, 225), c(110, 110, 110)),
            },
            Palette::ColourBlind => match k {
                K::Compound => (c(86, 180, 233), c(20, 80, 120)),
                K::Gene => (c(0, 158, 115), c(0, 80, 58)),
                K::Rna => (c(240, 228, 66), c(120, 112, 20)),
                K::Protein => (c(204, 121, 167), c(110, 50, 80)),
                K::Enzyme => (c(230, 159, 0), c(115, 80, 0)),
                K::Complex => (c(0, 114, 178), c(0, 50, 90)),
                K::Group => (c(180, 180, 180), c(80, 80, 80)),
                K::Map | K::Other => (c(225, 225, 225), c(90, 90, 90)),
            },
            Palette::Grayscale => match k {
                K::Compound => (c(255, 255, 255), c(0, 0, 0)),
                K::Gene => (c(215, 215, 215), c(0, 0, 0)),
                K::Rna => (c(195, 195, 195), c(0, 0, 0)),
                K::Protein => (c(170, 170, 170), c(0, 0, 0)),
                K::Enzyme => (c(235, 235, 235), c(0, 0, 0)),
                K::Complex | K::Group => (c(150, 150, 150), c(0, 0, 0)),
                K::Map | K::Other => (c(245, 245, 245), c(80, 80, 80)),
            },
        }
    }

    /// (fill, outline) of reactions.
    pub fn reaction(self) -> (Rgb, Rgb) {
        let c = |r, g, b| [r, g, b];
        match self {
            Palette::Distinct => (c(245, 125, 105), c(160, 45, 30)),
            Palette::Kegg => (c(255, 255, 255), c(0, 0, 0)),
            Palette::Sbml => (c(255, 214, 153), c(160, 100, 20)),
            Palette::WikiPathways => (c(255, 255, 255), c(90, 90, 90)),
            Palette::Escher => (c(51, 78, 117), c(30, 45, 70)),
            Palette::ColourBlind => (c(213, 94, 0), c(110, 45, 0)),
            Palette::Grayscale => (c(60, 60, 60), c(0, 0, 0)),
        }
    }
}
