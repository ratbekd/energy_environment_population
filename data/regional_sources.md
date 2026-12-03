# Regional anchor: Bangladesh (source notes, updated 2026-12-03)

Read and checked against the source page. Used in Section 6.4. theta_F = 0.99 since Round 15.

## Energy
- Primary energy imports rose from 47.7% to 62.5% of supply between FY2020-21 and FY2024-25. Renewables, including hydropower, are 2.3% of grid power generation (world average about 33.8%). Source: IEEFA, "With renewable power generation still at 2.3%, Bangladesh's fossil fuel imports rise by 14.8% in four years", 6 May 2026 (report "Fostering Bangladesh's energy transition", S. Alam). https://ieefa.org/articles/renewable-power-generation-still-23-bangladeshs-fossil-fuel-imports-rise-148-four-years
- Fossil share now sourced (see the last section): theta_F = 0.99 from the Energy Institute via OWID (Round 15). Still a quantity share, not a spending share. The 2.3% figure is a share of grid generation, not of spending on all energy. IEA energy-mix page did not load.

## Air pollution and child mortality
- Over 235,000 deaths from air pollution in 2021; over 19,000 deaths of children under five from air-pollution-related conditions. UNICEF Bangladesh press release on State of Global Air 2024 (HEI and UNICEF), 20 June 2024.
- Every resident lives above the WHO PM2.5 guideline (5 ug/m3) and the national standard (35 ug/m3). Meeting the WHO guideline would add 5.5 years of life expectancy. Dhaka district mean 76.4 ug/m3 (2023). PM2.5 rose 66.2% between 1998 and 2023. AQLI Bangladesh Fact Sheet 2025 (EPIC, University of Chicago).
- About 102,000 deaths a year attributable to PM2.5, including 5,258 under-five deaths from lower respiratory infections. CREA, "Public health impacts of fine particle air pollution in Bangladesh", Nesan, Thieriot and Kelly, 18 January 2025.
- Fossil share of PM2.5 (searched 2026-12-03): no source read gives a single national or Dhaka figure for fossil combustion's share of PM2.5. Closest figures, each read on the source page:
  - Brick kilns, which burn mostly coal with some wood, supply about 30-40% of measured PM2.5 in Greater Dhaka (2008-09 source apportionment at Farm Gate and Dhaka University). Source: UrbanEmissions.info, "Dhaka, Bangladesh" (updated November 2013), summarising Guttikunda, Begum and Wadud (2013), "Particulate pollution from brick kiln clusters in the Greater Dhaka region, Bangladesh", Air Quality, Atmosphere & Health, doi:10.1007/s11869-012-0187-2. The primary paper did not load (paywall), so check the figure there before citing it.
  - Black carbon, not total PM2.5: in winter 2013-14 at the University of Dhaka, traffic (46-50%) and coal (6-7%) together supplied about half of black carbon; biomass supplied the rest. Black carbon was about 9% of PM2.5. Salam, Andersson, Jeba, Haque, Khan and Gustafsson (2021), Environmental Science & Technology 55(18), 12243-12249, doi:10.1021/acs.est.1c03623.
  - Up to one fifth of PM2.5 in Dhaka division is transboundary, and small industries including brick kilns are the main local sector. World Bank (2022), "Breathing Heavy: New Evidence on Air Pollution and Health in Bangladesh", policy brief.
  - A country-level sector and fuel split for 2017 exists in the supplementary data of McDuffie et al. (2021), Nature Communications 12, 3594, doi:10.1038/s41467-021-23853-y; the main text gives only Bangladesh's windblown-dust share (1.5%). The supplement could not be downloaded here (blocked host).
- The paper does not use a fossil share of PM2.5, so nothing in the .tex depends on this.

## Renewable resource: hilsa
- Bangladesh lands 76% of the world hilsa catch; the fishery supports 0.5 million fishers directly and 2.5 million people in the value chain, worth US$2 billion. Hossain, Sarker, Sharifuzzaman and Chowdhury (2020), "Primary productivity connects hilsa fishery in the Bay of Bengal", Scientific Reports 10, 5659, doi:10.1038/s41598-020-62616-5.
- Hilsa is about 12% of fish production and about 1% of GDP (Mongabay, 19 June 2023; news, not peer reviewed; use only for context).
- Fish supplies about 60% of animal-source protein intake in Bangladesh. Sources: WorldFish (2024), "WorldFish in Bangladesh", Factsheet 2024-53, Penang: WorldFish ("Fish accounts for 60 percent of animal source protein intake in the country"; no data year or source given); and Rifat, Wahab, Rahman, Nahiduzzaman and Mamun (2023), "Nutritional value of the marine fish in Bangladesh and their potential to address malnutrition: A review", Heliyon 9(2), e13385, doi:10.1016/j.heliyon.2023.e13385 ("approximately 60% of total annual animal protein intake"; the same paragraph also says "two-third"). Use 60%, citing Rifat et al. (2023) as the peer-reviewed source; its data year sits in its references 6-7, not read.
- The paper does not use this share, so nothing in the .tex depends on it.
- Catch has risen, not fallen, so hilsa shows a stressed but not collapsing stock.

## Energy supply mix (IRENA)
- Total energy supply 2021: 2,261,533 TJ, of which renewable 526,461 TJ (23%, down from 32% in 2016). Imports 822,170 TJ (36% of supply); self-sufficiency 64% (85% in 2016). Electricity 2022: 93,912 GWh, renewable 1,592 GWh (2%: hydro 711, solar 864, wind 5, bioenergy 12). IRENA, Energy Profile: Bangladesh, last updated 31 July 2024. https://www.irena.org/IRENADocuments/Statistical_Profiles/Asia/Bangladesh_Asia_RE_SP.pdf
- The 23% renewable share of supply is mostly traditional biomass, which pollutes and is not "clean" in the model's sense (inference; the pie-chart split did not extract cleanly). Clean modern energy is about 2% of electricity. A fossil share of commercial energy near 0.97 to 0.98 fits these figures, but no source reports a spending share directly.
- The IEEFA import share (62.5%, FY2024-25) and the IRENA one (36%, 2021) differ in year and definition; IEEFA covers primary commercial energy.

## Fossil share of primary energy (added 2026-12-03)
- Fossil fuels supplied 98.9% of Bangladesh's primary energy in 2024 (99.2-99.4% in 2015-2023); gas 51.7%, oil 30.4%, coal 16.9%, hydro 0.5%, solar 0.6%. Fossil share of electricity 98.1% (2024). Source: Our World in Data energy dataset (owid-energy-data.csv, columns fossil_share_energy and fossil_share_elec), based on the Energy Institute Statistical Review of World Energy and Ember. This is a share of commercial primary energy; it excludes traditional biomass and is a quantity share, not a spending share.
