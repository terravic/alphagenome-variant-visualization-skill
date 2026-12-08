"""Generates the end-to-end architecture and workflow diagram for README.md."""

from pathlib import Path
from typing import Optional, Sequence

from PIL import Image, ImageDraw, ImageFont

REPO_ROOT = Path(__file__).resolve().parent.parent

_REGULAR_FONTS = (
    "/usr/share/fonts/truetype/roboto/unhinted/RobotoTTF/Roboto-Regular.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
    "/System/Library/Fonts/Supplemental/Arial.ttf",
    "C:/Windows/Fonts/segoeui.ttf",
    "C:/Windows/Fonts/arial.ttf",
)
_BOLD_FONTS = (
    "/usr/share/fonts/truetype/roboto/unhinted/RobotoTTF/Roboto-Bold.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "C:/Windows/Fonts/segoeuib.ttf",
    "C:/Windows/Fonts/arialbd.ttf",
)
_MONO_FONTS = (
    "/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationMono-Regular.ttf",
    "/System/Library/Fonts/Menlo.ttc",
    "C:/Windows/Fonts/consola.ttf",
)


def _load_font(candidates: Sequence[str], size: int) -> ImageFont.ImageFont:
    """Resolve the first available TrueType font across OSes, falling back cleanly."""
    for candidate in candidates:
        try:
            return ImageFont.truetype(candidate, size)
        except OSError:
            continue
    return ImageFont.load_default()


def generate_workflow_diagram(
    ui_screenshot_path: Optional[str] = None,
    output_path: Optional[str] = None,
) -> None:
    """Renders the clean 16:9 workflow diagram showing inputs, processing stages, and UI output."""
    screenshot_file = Path(ui_screenshot_path) if ui_screenshot_path else (REPO_ROOT / "assets" / "ui_screenshot.png")
    target_file = Path(output_path) if output_path else (REPO_ROOT / "assets" / "workflow_diagram.png")

    W, H = 2200, 1240
    bg_color = (255, 255, 255)
    img = Image.new("RGB", (W, H), bg_color)
    draw = ImageDraw.Draw(img)

    f_tag = _load_font(_BOLD_FONTS, 15)
    f_title = _load_font(_BOLD_FONTS, 36)
    f_subtitle = _load_font(_REGULAR_FONTS, 19)

    f_col_hdr = _load_font(_BOLD_FONTS, 16)
    f_badge = _load_font(_BOLD_FONTS, 13)

    f_card_title = _load_font(_BOLD_FONTS, 19)
    f_card_desc = _load_font(_REGULAR_FONTS, 15)
    f_mono = _load_font(_MONO_FONTS, 14)

    f_stage_hdr = _load_font(_BOLD_FONTS, 14)
    f_stage_title = _load_font(_BOLD_FONTS, 20)
    f_mod_name = _load_font(_BOLD_FONTS, 15)
    f_mod_sub = _load_font(_REGULAR_FONTS, 13)

    c_slate_900 = (15, 23, 42)
    c_slate_700 = (51, 65, 85)
    c_slate_600 = (71, 85, 105)
    c_slate_500 = (100, 116, 139)
    c_slate_300 = (203, 213, 225)
    c_slate_200 = (226, 232, 240)
    c_slate_100 = (241, 245, 249)
    c_slate_50 = (248, 250, 252)
    c_sky_600 = (2, 132, 199)
    c_red_600 = (220, 38, 38)
    c_red_50 = (254, 242, 242)
    c_red_200 = (254, 202, 202)

    def draw_rounded_rect(draw_obj, box, radius, fill=None, outline=None, width=1):
        draw_obj.rounded_rectangle(
            box, radius=radius, fill=fill, outline=outline, width=width
        )

    # Header
    draw.text(
        (W // 2, 42),
        "COMPUTATIONAL GENOMICS ARCHITECTURE",
        font=f_tag,
        fill=c_sky_600,
        anchor="mm",
    )
    draw.text(
        (W // 2, 82),
        "AlphaGenome Variant Visualization and Interpretation Skill",
        font=f_title,
        fill=c_slate_900,
        anchor="mm",
    )
    draw.text(
        (W // 2, 120),
        "Automated functional regulatory analysis across 11 molecular modalities and interactive multi-track WebGL dashboard compilation",
        font=f_subtitle,
        fill=c_slate_600,
        anchor="mm",
    )

    top_y = 165
    bot_y = H - 45
    col1_x, col1_w = 55, 430
    arrow1_x, arrow1_w = col1_x + col1_w, 55
    col2_x, col2_w = arrow1_x + arrow1_w, 540
    arrow2_x, arrow2_w = col2_x + col2_w, 55
    col3_x = arrow2_x + arrow2_w
    col3_w = W - col3_x - 55

    def draw_col_header(x, w, title, badge_text):
        draw.text((x, top_y), title, font=f_col_hdr, fill=c_slate_700)
        bw = draw.textlength(badge_text, font=f_badge) + 20
        bx = x + w - bw
        draw_rounded_rect(
            draw, [bx, top_y - 3, bx + bw, top_y + 21], radius=4, fill=c_slate_100
        )
        draw.text(
            (bx + bw / 2, top_y + 9),
            badge_text,
            font=f_badge,
            fill=c_slate_600,
            anchor="mm",
        )
        draw.line([(x, top_y + 30), (x + w, top_y + 30)], fill=c_slate_200, width=2)

    # COLUMN 1: DATA INPUTS
    draw_col_header(col1_x, col1_w, "1. DATA INPUTS", "INPUT")

    c1a_top = top_y + 48
    c1a_h = 460
    draw_rounded_rect(
        draw,
        [col1_x, c1a_top, col1_x + col1_w, c1a_top + c1a_h],
        radius=8,
        fill=(255, 255, 255),
        outline=c_slate_300,
        width=1,
    )
    draw.text(
        (col1_x + 24, c1a_top + 24),
        "Option A: Natural Language Query",
        font=f_card_title,
        fill=c_slate_900,
    )

    desc_a = (
        "Conversational prompt specifying genomic\n"
        "coordinate, allele substitution, target gene,\n"
        "and tissue context."
    )
    draw.multiline_text(
        (col1_x + 24, c1a_top + 56), desc_a, font=f_card_desc, fill=c_slate_600, spacing=6
    )

    code_a_top = c1a_top + 132
    draw_rounded_rect(
        draw,
        [col1_x + 24, code_a_top, col1_x + col1_w - 24, code_a_top + 130],
        radius=6,
        fill=c_slate_50,
        outline=c_slate_200,
        width=1,
    )
    code_a_lines = [
        ("Variant: ", "chr21:46126238 G>C"),
        ("Gene:    ", "COL6A2 (Ensembl GTF)"),
        ("Tissue:  ", "Skeletal Muscle"),
        ("Action:  ", "Quantify & Visualize"),
    ]
    for idx, (k, v) in enumerate(code_a_lines):
        ly = code_a_top + 16 + idx * 26
        draw.text((col1_x + 38, ly), k, font=f_mono, fill=c_sky_600)
        kw = draw.textlength(k, font=f_mono)
        draw.text((col1_x + 38 + kw, ly), v, font=f_mono, fill=c_slate_900)

    prompt_box_top = code_a_top + 148
    draw_rounded_rect(
        draw,
        [col1_x + 24, prompt_box_top, col1_x + col1_w - 24, c1a_top + c1a_h - 24],
        radius=6,
        fill=(255, 255, 255),
        outline=c_slate_200,
        width=1,
    )
    draw.text(
        (col1_x + 36, prompt_box_top + 14),
        "Sample Prompt:",
        font=f_badge,
        fill=c_slate_500,
    )
    sample_prompt = (
        '"Analyze chr21:46126238 G>C in COL6A2\n'
        "in skeletal muscle. Quantify splicing impact,\n"
        'exon skipping, and generate the dashboard."'
    )
    draw.multiline_text(
        (col1_x + 36, prompt_box_top + 36),
        sample_prompt,
        font=f_card_desc,
        fill=c_slate_700,
        spacing=5,
    )

    c1b_top = c1a_top + c1a_h + 24
    draw_rounded_rect(
        draw,
        [col1_x, c1b_top, col1_x + col1_w, bot_y],
        radius=8,
        fill=(255, 255, 255),
        outline=c_slate_300,
        width=1,
    )
    draw.text(
        (col1_x + 24, c1b_top + 24),
        "Option B: Structured Pipeline File",
        font=f_card_title,
        fill=c_slate_900,
    )
    desc_b = (
        "Direct attachment of pre-computed variant\n"
        "payloads or sequencing splice read counts."
    )
    draw.multiline_text(
        (col1_x + 24, c1b_top + 56), desc_b, font=f_card_desc, fill=c_slate_600, spacing=6
    )

    code_b_top = c1b_top + 118
    draw_rounded_rect(
        draw,
        [col1_x + 24, code_b_top, col1_x + col1_w - 24, code_b_top + 105],
        radius=6,
        fill=c_slate_50,
        outline=c_slate_200,
        width=1,
    )
    code_b_lines = [
        ("File:    ", "sample_variant_upload.json"),
        ("Formats: ", ".json"),
        ("Schema:  ", "11 Epigenomic Modalities"),
    ]
    for idx, (k, v) in enumerate(code_b_lines):
        ly = code_b_top + 16 + idx * 26
        draw.text((col1_x + 38, ly), k, font=f_mono, fill=c_sky_600)
        kw = draw.textlength(k, font=f_mono)
        draw.text((col1_x + 38 + kw, ly), v, font=f_mono, fill=c_slate_900)

    # ARROW 1
    mid_y = (top_y + 48 + bot_y) // 2
    ax1_start = arrow1_x + 12
    ax1_end = arrow1_x + arrow1_w - 12
    draw.line([(ax1_start, mid_y), (ax1_end, mid_y)], fill=c_slate_500, width=3)
    draw.polygon(
        [(ax1_end, mid_y), (ax1_end - 10, mid_y - 7), (ax1_end - 10, mid_y + 7)],
        fill=c_slate_500,
    )

    # COLUMN 2: ALPHAGENOME ENGINE
    draw_col_header(col2_x, col2_w, "2. CORE ANALYTICAL WORKFLOW", "PROCESSING")

    eng_top = top_y + 48
    draw_rounded_rect(
        draw,
        [col2_x, eng_top, col2_x + col2_w, bot_y],
        radius=10,
        fill=c_slate_50,
        outline=c_slate_300,
        width=2,
    )

    s1_top = eng_top + 24
    s1_h = 560
    draw_rounded_rect(
        draw,
        [col2_x + 22, s1_top, col2_x + col2_w - 22, s1_top + s1_h],
        radius=8,
        fill=(255, 255, 255),
        outline=c_slate_300,
        width=1,
    )
    draw.text((col2_x + 42, s1_top + 20), "STAGE 1", font=f_stage_hdr, fill=c_sky_600)
    draw.text(
        (col2_x + 42, s1_top + 42),
        "Quantitative Biological Processing",
        font=f_stage_title,
        fill=c_slate_900,
    )

    modules_s1 = [
        (
            "Gene & Transcript Resolution",
            "Maps coordinates to Ensembl exons, strand, and TSS intervals",
        ),
        (
            "Biosample Ontology Resolver",
            "Standardizes tissue terms to UBERON, CL, and EFO CURIEs",
        ),
        (
            "Splicing & Delta PSI Engine",
            "Evaluates canonical splice donor/acceptor loss and NMD risk",
        ),
        (
            "In-Silico Mutagenesis & Motif Scanner",
            "Computes 40bp perturbation matrices and JASPAR PWM shifts",
        ),
    ]

    mod_top = s1_top + 82
    for idx, (m_title, m_sub) in enumerate(modules_s1):
        my = mod_top + idx * 112
        draw_rounded_rect(
            draw,
            [col2_x + 42, my, col2_x + col2_w - 42, my + 94],
            radius=6,
            fill=c_slate_50,
            outline=c_slate_200,
            width=1,
        )
        draw.rounded_rectangle(
            [col2_x + 42, my, col2_x + 48, my + 94], radius=2, fill=c_sky_600
        )
        draw.text((col2_x + 62, my + 20), m_title, font=f_mod_name, fill=c_slate_900)
        draw.text((col2_x + 62, my + 48), m_sub, font=f_mod_sub, fill=c_slate_600)

    conn_y = s1_top + s1_h + 28
    draw.text(
        (col2_x + col2_w // 2, conn_y),
        "Structured JSON Intermediate",
        font=f_badge,
        fill=c_slate_600,
        anchor="mm",
    )
    draw.line(
        [(col2_x + col2_w // 2, s1_top + s1_h + 6), (col2_x + col2_w // 2, conn_y - 12)],
        fill=c_slate_500,
        width=2,
    )
    draw.line(
        [(col2_x + col2_w // 2, conn_y + 12), (col2_x + col2_w // 2, conn_y + 28)],
        fill=c_slate_500,
        width=2,
    )
    draw.polygon(
        [
            (col2_x + col2_w // 2, conn_y + 32),
            (col2_x + col2_w // 2 - 6, conn_y + 22),
            (col2_x + col2_w // 2 + 6, conn_y + 22),
        ],
        fill=c_slate_500,
    )

    s2_top = conn_y + 38
    s2_h = bot_y - 24 - s2_top
    draw_rounded_rect(
        draw,
        [col2_x + 22, s2_top, col2_x + col2_w - 22, s2_top + s2_h],
        radius=8,
        fill=(255, 255, 255),
        outline=c_slate_300,
        width=1,
    )
    draw.text((col2_x + 42, s2_top + 20), "STAGE 2", font=f_stage_hdr, fill=c_sky_600)
    draw.text(
        (col2_x + 42, s2_top + 42),
        "Interactive UI Dashboard Compilation",
        font=f_stage_title,
        fill=c_slate_900,
    )

    modules_s2 = [
        (
            "Causal Mechanism Synthesis",
            "Constructs 5-stage biological cascade from DNA to phenotype",
        ),
        (
            "Standalone WebGL & HTML5 Bundler",
            "Compiles zero-dependency interactive visual artifact",
        ),
    ]

    mod2_top = s2_top + 82
    for idx, (m_title, m_sub) in enumerate(modules_s2):
        my = mod2_top + idx * 108
        draw_rounded_rect(
            draw,
            [col2_x + 42, my, col2_x + col2_w - 42, my + 90],
            radius=6,
            fill=c_slate_50,
            outline=c_slate_200,
            width=1,
        )
        draw.rounded_rectangle(
            [col2_x + 42, my, col2_x + 48, my + 90], radius=2, fill=c_sky_600
        )
        draw.text((col2_x + 62, my + 18), m_title, font=f_mod_name, fill=c_slate_900)
        draw.text((col2_x + 62, my + 46), m_sub, font=f_mod_sub, fill=c_slate_600)

    # ARROW 2
    ax2_start = arrow2_x + 12
    ax2_end = arrow2_x + arrow2_w - 12
    draw.line([(ax2_start, mid_y), (ax2_end, mid_y)], fill=c_slate_500, width=3)
    draw.polygon(
        [(ax2_end, mid_y), (ax2_end - 10, mid_y - 7), (ax2_end - 10, mid_y + 7)],
        fill=c_slate_500,
    )

    # COLUMN 3: OUTPUTS & UI
    draw_col_header(
        col3_x, col3_w, "3. DATA OUTPUTS & INTERACTIVE UI DASHBOARD", "OUTPUT"
    )

    out1_top = top_y + 48
    out1_h = 195
    draw_rounded_rect(
        draw,
        [col3_x, out1_top, col3_x + col3_w, out1_top + out1_h],
        radius=8,
        fill=(255, 255, 255),
        outline=c_slate_300,
        width=1,
    )
    draw.text(
        (col3_x + 24, out1_top + 22),
        "Executive Biological Summary (Chat Response)",
        font=f_card_title,
        fill=c_slate_900,
    )

    sev_text = "HIGH REGULATORY SEVERITY (94%)"
    sev_w = draw.textlength(sev_text, font=f_badge) + 20
    draw_rounded_rect(
        draw,
        [col3_x + col3_w - 24 - sev_w, out1_top + 18, col3_x + col3_w - 24, out1_top + 44],
        radius=4,
        fill=c_red_50,
        outline=c_red_200,
        width=1,
    )
    draw.text(
        (col3_x + col3_w - 24 - sev_w / 2, out1_top + 31),
        sev_text,
        font=f_badge,
        fill=c_red_600,
        anchor="mm",
    )

    metrics = [
        ("PRIMARY MECHANISM", "Splice Donor Loss", True),
        ("SPLICING SHIFT", "Delta PSI = -0.960", True),
        ("TRANSCRIPT IMPACT", "Exon 3 Skipping", False),
        ("EXPRESSION CONSEQUENCE", "-65% via NMD", True),
    ]
    grid_top = out1_top + 64
    grid_w = col3_w - 48
    box_w = (grid_w - 36) // 4
    for idx, (lbl, val, is_alert) in enumerate(metrics):
        bx = col3_x + 24 + idx * (box_w + 12)
        draw_rounded_rect(
            draw,
            [bx, grid_top, bx + box_w, grid_top + 105],
            radius=6,
            fill=c_slate_50,
            outline=c_slate_200,
            width=1,
        )
        draw.text((bx + 14, grid_top + 22), lbl, font=f_badge, fill=c_slate_500)
        draw.text(
            (bx + 14, grid_top + 55),
            val,
            font=f_card_title,
            fill=c_red_600 if is_alert else c_slate_900,
        )

    # Output 2: UI Browser Frame
    browser_top = out1_top + out1_h + 24
    browser_h = bot_y - browser_top
    draw_rounded_rect(
        draw,
        [col3_x, browser_top, col3_x + col3_w, bot_y],
        radius=8,
        fill=(15, 23, 42),
        outline=c_slate_300,
        width=1,
    )

    bar_h = 42
    draw_rounded_rect(
        draw,
        [col3_x, browser_top, col3_x + col3_w, browser_top + bar_h],
        radius=8,
        fill=(30, 41, 59),
    )
    draw.rectangle(
        [col3_x, browser_top + bar_h - 8, col3_x + col3_w, browser_top + bar_h],
        fill=(30, 41, 59),
    )

    for i, dot_col in enumerate([(239, 68, 68), (245, 158, 11), (16, 185, 129)]):
        dx = col3_x + 20 + i * 18
        dy = browser_top + bar_h // 2
        draw.ellipse([dx - 5, dy - 5, dx + 5, dy + 5], fill=dot_col)

    url_x = col3_x + 84
    url_w = col3_w - 104
    draw_rounded_rect(
        draw,
        [url_x, browser_top + 8, url_x + url_w, browser_top + bar_h - 8],
        radius=4,
        fill=(15, 23, 42),
        outline=(51, 65, 85),
        width=1,
    )
    draw.text(
        (url_x + 14, browser_top + bar_h // 2),
        "ui/alphagenome_dashboard.html  —  Interactive 6-Panel WebGL & Multi-Track Studio",
        font=f_mono,
        fill=(148, 163, 184),
        anchor="lm",
    )

    ui_img = Image.open(screenshot_file)
    content_w = col3_w - 4
    content_h = browser_h - bar_h - 4

    scale = content_w / ui_img.width
    scaled_h = int(ui_img.height * scale)
    ui_scaled = ui_img.resize((content_w, scaled_h), Image.Resampling.LANCZOS)
    ui_cropped = ui_scaled.crop((0, 0, content_w, content_h - 14))

    img.paste(ui_cropped, (col3_x + 2, browser_top + bar_h + 16))
    img.save(target_file, quality=95)


if __name__ == "__main__":
    generate_workflow_diagram()
