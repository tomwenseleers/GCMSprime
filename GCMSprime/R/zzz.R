.onAttach <- function(libname, pkgname) {
  packageStartupMessage(
    "Thank you for using GCMSprime. We developed it over many years without\n",
    "dedicated funding. Please consider a donation to support further development\n",
    "and keep GCMSprime free for academic and industrial laboratories alike.\n",
    "Donate online: https://icts.kuleuven.be/apps/fondsen/4001939/en/donate\n",
    "KU Leuven IBAN: BE45 7340 1941 7789 | Reference: +++400/0030/88578+++\n\n",
    "Industrial partners can commission new features under a dedicated contract.\n",
    "Contact Professor Tom Wenseleers at tom.wenseleers@kuleuven.be."
  )
}
