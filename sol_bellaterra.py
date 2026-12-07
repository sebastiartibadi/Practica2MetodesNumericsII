
import requests
import pandas as pd
from datetime import datetime

# Coordenades de Bellaterra
lat = 41.50
lng = 2.10

# Consultar totes les dates en una sola petició
url = "https://api.sunrise-sunset.org/v2"

params = {
    "lat": lat,
    "lng": lng,
    "date_start": "2027-07-05",
    "date_end": "2028-07-04"
}

response = requests.get(url, params=params)
response.raise_for_status()

dies = response.json()["days"]

# Preparar les tres columnes
files = []

for dia in dies:
    data = datetime.strptime(
        dia["date"], "%Y-%m-%d"
    ).strftime("%d/%m/%Y")

    hora = datetime.fromisoformat(
        dia["sunrise"]
    ).strftime("%H:%M")

    hores_sol = dia["day_length"] / 3600

    files.append([data, hora, f"{hores_sol:.2f}"])

# Crear CSV sense capçaleres
df = pd.DataFrame(files)

df.to_csv(
    "sol_bellaterra.csv",
    index=False,
    header=False,
    sep=","
)

print("CSV creat correctament!")
print("Nombre de dies:", len(df))
print(df.head())
