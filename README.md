#  Estabilidad del análisis diferencial con Snakemake

## Integrantes
**Álvaro Cintado Chaves**
**Juan Miranda Castillo**
**Marco Antonio Sánchez Villodres**

## 2. Lenguaje Elegido
**Python**

## Creación del entorno funcional de Snakemake
Crear entorno a partir del environment.yml ejecutando el siguiente el código que aparece a continuación  

``` bash
conda env create -p ./.venv -f environment.yml
```

## Ubicación de los datos
Previamente a ejecutar el análisis, es necesario que tanto los conteos como los metadatos a utilizar se encuentren en la siguiente localización y con estos nombres específicos:

data/raw/counts.csv.gz
data/raw/metadata.csv.gz



## Contribuciones
