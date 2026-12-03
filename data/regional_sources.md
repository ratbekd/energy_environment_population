# Regional anchor: Bangladesh (draft source notes, 2026-12-02)

Section 6.4 uses theta_F = 0.99, based on the commercial primary-energy quantity share described below. Round 11 used 0.97.

## Energy
- Primary energy imports rose from 47.7% to 62.5% of supply between FY2020-21 and FY2024-25. Renewables, including hydropower, are 2.3% of grid power generation (world average about 33.8%). Source: IEEFA, "With renewable power generation still at 2.3%, Bangladesh's fossil fuel imports rise by 14.8% in four years", 6 May 2026 (report "Fostering Bangladesh's energy transition", S. Alam). https://ieefa.org/articles/renewable-power-generation-still-23-bangladeshs-fossil-fuel-imports-rise-148-four-years
- Fossil share now sourced (see the last section): theta_F = 0.99 from the Energy Institute via OWID (Round 15). Still a quantity share, not a spending share. The 2.3% figure is a share of grid generation, not of spending on all energy. IEA energy-mix page did not load.

## Air pollution and child mortality
- Over 235,000 deaths from air pollution in 2021; over 19,000 deaths of children under five from air-pollution-related conditions. UNICEF Bangladesh press release on State of Global Air 2024 (HEI and UNICEF), 20 June 2024.
- Every resident lives above the WHO PM2.5 guideline (5 ug/m3) and the national standard (35 ug/m3). Meeting the WHO guideline would add 5.5 years of life expectancy. Dhaka district mean 76.4 ug/m3 (2023). PM2.5 rose 66.2% between 1998 and 2023. AQLI Bangladesh Fact Sheet 2025 (EPIC, University of Chicago).
- About 102,000 deaths a year attributable to PM2.5, including 5,258 under-five deaths from lower respiratory infections. CREA, "Public health impacts of fine particle air pollution in Bangladesh", Nesan, Thieriot and Kelly, 18 January 2025.
- NOT SOURCED: share of PM2.5 from fossil combustion (candidate: Lelieveld et al. 2023, BMJ; not yet read).

## Renewable resource: hilsa
- Bangladesh lands 76% of the world hilsa catch; the fishery supports 0.5 million fishers directly and 2.5 million people in the value chain, worth US$2 billion. Hossain, Sarker, Sharifuzzaman and Chowdhury (2020), "Primary productivity connects hilsa fishery in the Bay of Bengal", Scientific Reports 10, 5659, doi:10.1038/s41598-020-62616-5.
- Hilsa is about 12% of fish production and about 1% of GDP (Mongabay, 19 June 2023; news, not peer reviewed; use only for context).
- NOT SOURCED: share of animal protein from fish (candidate: FAO or Belton et al.; not yet read). Catch has risen, not fallen, so hilsa shows a stressed but not collapsing stock.

## Energy supply mix (IRENA)
- Total energy supply 2021: 2,261,533 TJ, of which renewable 526,461 TJ (23%, down from 32% in 2016). Imports 822,170 TJ (36% of supply); self-sufficiency 64% (85% in 2016). Electricity 2022: 93,912 GWh, renewable 1,592 GWh (2%: hydro 711, solar 864, wind 5, bioenergy 12). IRENA, Energy Profile: Bangladesh, last updated 31 July 2024. https://www.irena.org/IRENADocuments/Statistical_Profiles/Asia/Bangladesh_Asia_RE_SP.pdf
- The 23% renewable share of supply is mostly traditional biomass, which pollutes and is not "clean" in the model's sense (inference; the pie-chart split did not extract cleanly). Clean modern energy is about 2% of electricity. A fossil share of commercial energy near 0.97 to 0.98 fits these figures, but no source reports a spending share directly.
- The IEEFA import share (62.5%, FY2024-25) and the IRENA one (36%, 2021) differ in year and definition; IEEFA covers primary commercial energy.

## Fossil share of primary energy (added 2026-12-03)
- Fossil fuels supplied 98.9% of Bangladesh's primary energy in 2024 (99.2-99.4% in 2015-2023); gas 51.7%, oil 30.4%, coal 16.9%, hydro 0.5%, solar 0.6%. Fossil share of electricity 98.1% (2024). Source: Our World in Data energy dataset (owid-energy-data.csv, columns fossil_share_energy and fossil_share_elec), based on the Energy Institute Statistical Review of World Energy and Ember. This is a share of commercial primary energy; it excludes traditional biomass and is a quantity share, not a spending share.
