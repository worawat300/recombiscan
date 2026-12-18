# Third-party software distributed with RecombiScan

The installers bundle the programs below. Each keeps its own licence and
copyright; RecombiScan only calls them.

| Program | Used for | Licence | Home |
|---|---|---|---|
| Python | runs RecombiScan | PSF | python.org |
| NumPy | array arithmetic in every method | BSD-3-Clause | numpy.org |
| SciPy | the statistical distributions behind the p-values | BSD-3-Clause | scipy.org |
| MAFFT | aligning input that is not aligned yet | BSD | mafft.cbrc.jp |
| IQ-TREE | maximum-likelihood trees, UFBoot support, the AU test | GPL-2.0-or-later | iqtree.github.io |

The Windows installer also carries a minimal Ubuntu root filesystem, used as a
WSL distribution to run the two programs above, which have no Windows builds on
bioconda. Its packages keep their own licences.

## Methods implemented inside RecombiScan

These are implementations written for this program, not bundled code. The
papers that describe the methods:

- RDP -- Martin & Rybicki 2000, *Bioinformatics* 16:562-563
- Bootscan -- Salminen et al. 1995; Martin, Posada, Crandall & Williamson 2005
- MaxChi -- Maynard Smith 1992
- Chimaera -- Posada & Crandall 2001
- SiScan -- Gibbs, Armstrong & Gibbs 2000
- PHI test -- Bruen, Philippe & Bryant 2006, *Genetics*
- AU test -- Shimodaira 2002, *Syst Biol* 51(3):492-508
- UFBoot2 -- Hoang et al. 2018, *MBE* 35(2):518-522
- Robinson-Foulds distance -- Robinson & Foulds 1981
