from other_sources import *


def main():
    main_gate()
    getxml("PMC6112415")
    geo("GSE108391")
    url = "https://repository.icr.ac.uk/server/api/core/bitstreams/5234649a-a5a0-4ced-afb8-99069ca4b0d2/content"
    assert fetch("PMC6112415/ICR_supplementary_tables.xlsx", url, "xlsx")
    # Cell supplementary Data File S1 provides histology/patient context.
    fetch(
        "PMC6428276/Cell_supplemental_information.pdf",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0092867415003736-mmc1.pdf",
        "pdf",
    )
    fetch(
        "PMC6428276/author_copy_Cell_2015.pdf",
        "https://www.hubrecht.eu/app/uploads/2017/11/PIIS0092867415003736.pdf",
        "pdf",
    )
    name = "NIHMS82103-supplement-supp_info_biobank.docx"
    fetch(
        "PMC6428276/" + name,
        [
            "https://pmc.ncbi.nlm.nih.gov/articles/instance/6428276/bin/" + name,
            "https://europepmc.org/articles/PMC6428276/bin/" + name,
        ],
        "zip",
    )


if __name__ == "__main__":
    main()
