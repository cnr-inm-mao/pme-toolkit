"""Descriptive metadata for the scientific documentation, without changing its layout."""
BASE = "https://cnr-inm-mao.github.io/pme-toolkit/"
GROUP = "https://cnr-inm-mao.github.io/"
SOFTWARE = GROUP + "software/pme-toolkit/#software"
DESCRIPTIONS = {
    "index.md": "Open-source Parametric Model Embedding (PME) toolkit for design-space dimensionality reduction, with Python and MATLAB implementations and analytical backmapping.",
    "tutorials/index.md": "Worked scientific tutorials on Parametric Model Embedding and design-space dimensionality reduction.",
    "tutorials/getting-started.md": "Run a first PME model on the published RAE2822 airfoil benchmark using PME-toolkit.",
    "tutorials/rae2822.md": "Learn PME analytical backmapping and exact regeneration of retained geometric variability for an affine RAE2822 parameterizer, with Python and MATLAB examples.",
    "quickstart.md": "Install and run PME-toolkit in Python or MATLAB using reproducible JSON-driven dimensionality reduction and backmapping examples.",
    "workflow.md": "The PME-toolkit workflow for preparing design variables, geometry and physics, fitting reduced design spaces and reconstructing native variables.",
    "snapshot.md": "Direct and snapshot eigensolvers, weighted PME, numerical-rank control and streamed observation APIs for large design-space datasets.",
    "input_data.md": "Input data conventions for Parametric Model Embedding, including geometry, native design variables and optional physical observations.",
    "config_spec.md": "JSON configuration reference for PME-toolkit fitting workflows, solver selection and weighted design-space embeddings.",
    "benchmarks.md": "Reproducible benchmark configurations for PME-based dimensionality reduction in engineering shape optimization.",
    "datasets.md": "Benchmark datasets and their organization for dimensionality reduction and reproducible PME-toolkit workflows.",
    "reproducibility.md": "Validation and reproducibility protocols for PME-toolkit, including MATLAB–Python comparisons and large streamed experiments.",
    "zenodo-regression.md": "Reproducible airfoil dataset regression comparing PME, PI-PME and PD-PME across solver settings and implementations.",
    "backmapping.md": "Analytical reconstruction of original parametric design variables from reduced PME coordinates.",
    "backmapping_config.md": "Configuration reference for PME-toolkit analytical backmapping workflows.",
    "visualization.md": "Visualizing modes, variance and reduced design representations using PME-toolkit.",
    "python_api.md": "Python API reference for PME-toolkit fitting, reduced-space projection and backmapping.",
    "matlab_api.md": "MATLAB API reference for PME-toolkit fitting, reduced-space projection and backmapping.",
    "citation.md": "How to cite PME-toolkit software, its Zenodo archive and methodological research on Parametric Model Embedding.",
}


def on_page_markdown(markdown, page, config, files, **kwargs):
    path = page.file.src_uri
    description = page.meta.get("description") or DESCRIPTIONS.get(path, config.site_description)
    page.meta["description"] = description
    url = page.canonical_url or BASE + page.url
    software = {
        "@type": "SoftwareSourceCode", "@id": SOFTWARE,
        "name": "PME-toolkit",
        "url": BASE,
        "description": DESCRIPTIONS["index.md"],
        "codeRepository": "https://github.com/cnr-inm-mao/pme-toolkit",
        "programmingLanguage": ["Python", "MATLAB"],
        "license": "https://opensource.org/license/mit",
        "identifier": "10.5281/zenodo.18962859",
        "sameAs": ["https://pypi.org/project/pme-toolkit/", "https://doi.org/10.5281/zenodo.18962859"],
        "author": {
            "@type": "Person", "@id": "https://aserani.github.io/#person",
            "name": "Andrea Serani",
            "sameAs": ["https://orcid.org/0000-0002-8814-1793", "https://www.wikidata.org/wiki/Q58209210"]
        },
        "provider": {
            "@type": "Organization", "@id": GROUP + "#organization",
            "name": "MAO Research Group", "url": GROUP
        }
    }
    site = {
        "@type": "WebSite", "@id": BASE + "#website",
        "name": "PME-toolkit", "url": BASE, "inLanguage": "en"
    }
    web_page = {
        "@type": "WebPage", "@id": url + "#webpage",
        "name": "PME-toolkit" if path == "index.md" else page.title,
        "url": url, "description": description, "inLanguage": "en",
        "isPartOf": {"@id": site["@id"]},
        "about": {"@id": SOFTWARE}
    }
    if path == "index.md":
        web_page["mainEntity"] = {"@id": SOFTWARE}
    page.meta["pme_schema"] = {"@context": "https://schema.org", "@graph": [software, site, web_page]}
    return markdown
