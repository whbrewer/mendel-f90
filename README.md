# Mendel's Accountant

Mendel's Accountant (MENDEL) is an advanced numerical simulation program
for modeling genetic change over time. It was developed collaboratively
by Sanford, Baumgardner, Brewer, Gibson, and ReMine.

## Installation

- Build: edit `Makefile`, then run `make`.
- Linux (gfortran):
  - Debian/Ubuntu (Open MPI): `sudo apt-get install gfortran openmpi-bin libopenmpi-dev`
  - Debian/Ubuntu (MPICH): `sudo apt-get install gfortran mpich`
  - Redhat/CentOS (Open MPI): `sudo yum install gcc-gfortran openmpi openmpi-devel`
  - Redhat/CentOS (MPICH): `sudo yum install gcc-gfortran mpich mpich-devel`
- macOS (Homebrew):
  - `brew install gcc` (includes `gfortran`)
  - `brew install open-mpi`

## SPC integration

Mendel's Accountant was designed to work with the Scientific Platform for
the Cloud (SPC). Setup instructions:
https://github.com/whbrewer/spc

Run `make dist` to package for deployment.

## References

1. Sanford et al., "Mendel's Accountant: A biologically realistic forward-time population genetics program." Scalable Computing: Practice and Experience 8, no. 2 (2007). [Link](https://scpe.org/index.php/scpe/article/view/407)
1. Sanford et al., "Using computer simulation to understand mutation accumulation dynamics and genetic load." In International Conference on Computational Science, 386-392. Berlin, Heidelberg: Springer Berlin Heidelberg, 2007. [Link](https://link.springer.com/chapter/10.1007/978-3-540-72586-2_55)
1. Baumgardner et al., "Mendel's Accountant: A new population genetics simulation tool for studying mutation and natural selection." In Proceedings of the Sixth International Conference on Creationism, vol. 8798. 2008. [Link](https://www.internationalconferenceoncreationism.com/proceedings-of-the-6th-international-conference-on-creationism-2008/)
1. Sanford et al., "Using numerical simulation to test the validity of neo-Darwinian theory." In Proceedings of the International Conference on Creationism, vol. 6, no. 1, 16. 2008. [Link](https://www.internationalconferenceoncreationism.com/proceedings-of-the-6th-international-conference-on-creationism-2008/)
1. Sanford et al., "Selection threshold severely constrains capture of beneficial mutations." In Biological Information: New Perspectives, 264-297. 2013. [Link](https://www.worldscientific.com/doi/abs/10.1142/9789814508728_0011)
1. Brewer et al., "Information loss: potential for accelerating natural genetic attenuation of RNA viruses." In Biological Information: New Perspectives, 369-384. 2013. [Link](https://www.worldscientific.com/doi/abs/10.1142/9789814508728_0015)
1. Brewer et al., "Using numerical simulation to test the 'mutation-count' hypothesis." In Biological Information: New Perspectives, 298-311. 2013. [Link](https://www.worldscientific.com/doi/abs/10.1142/9789814508728_0012)
1. Gibson et al., "Can Purifying Natural Selection Preserve Biological Information?" In Biological Information: New Perspectives, 232-263. 2013. [Link](https://www.worldscientific.com/worldscibooks/10.1142/8818)
1. Baumgardner et al., "Can synergistic epistasis halt mutation accumulation? Results from numerical simulation." In Biological Information: New Perspectives, 312-337. 2013. [Link](https://www.worldscientific.com/worldscibooks/10.1142/8818)
1. Rupe and Sanford, "Using numerical simulation to better understand fixation rates, and establishment of a new principle: Haldane's ratchet." In Proceedings of the International Conference on Creationism, vol. 7, no. 1, p. 32. 2013. [Link](https://www.internationalconferenceoncreationism.com/proceedings-of-the-seventh-international-conference-on-creationism-2013/)
1. Sanford et al., "The waiting time problem in a model hominin population." Theoretical Biology and Medical Modelling 12, no. 1 (2015): 18. [Link](https://link.springer.com/article/10.1186/s12976-015-0016-z)
1. Sanford et al., "Adam and Eve, designed diversity, and allele frequencies." 2018. [Link](https://www.internationalconferenceoncreationism.com/proceedings-of-the-8th-international-conference-on-creationism-2018/)

## Impact of Mendel's Accountant in the Scientific Literature

The Mendel's Accountant papers have accumulated over 200 citations across peer-reviewed literature, with citing works
appearing in flagship journals including Genetics, Evolution, Journal of Mathematical Biology, Journal of Theoretical
Biology, Genome Biology and Evolution, Current Genomics, and Human Genomics. The tool is recognized in survey literature as
part of the standard toolkit for forward-time population genetic simulation, cited alongside tools such as SLiM and simuPOP.
The mutation accumulation and information loss framework has also found application in biomedical research, with COVID-19
papers in Viruses (2022, 120 citations) and Nephron (2021, 87 citations) drawing on this work to model SARS-CoV-2 mutation
dynamics.
