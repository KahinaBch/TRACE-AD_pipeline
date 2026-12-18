# Map data for the ancestry maps

- `world.csv`: country outlines (longitude, latitude, polygon number) from the public domain
  [Natural Earth](https://www.naturalearthdata.com) 1:50m data, as shipped in the R package
  `maps` (`map_data("world")`). Rounded to 0.1 degree; islands smaller than about 0.5 square
  degrees are left out.
- `regions.csv`: where each reference-panel ancestry is placed on the maps: the mean
  latitude and longitude of its HGDP + 1000 Genomes source populations (each population
  counted once), from the gnomAD HGDP + 1kGP sample metadata. Ancestry codes as in
  `../b38_sample_map.txt` (MID is shown as MENA in the results).
