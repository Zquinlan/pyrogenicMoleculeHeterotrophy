# Pyrogenic organic matter remineralization experiments

Collaborators and contributors: Zachary A. Quinlan, Chris B. Wall, Loreto Paulino Jr., Riley Johnson, Justin Han, Craig E. Nelson, Claire Moreland-Ochoa

### Abstract:
Wildfires are becoming more preavlent across the globe. While their impacts on terrestrial and freshwater ecosystems have been studied. Little is known about their impact on marine ecosystems. Herein we have begin the analyze how deposition of pyrogenic organic matter can radically change the organic matter pool in coastal ecosystems with consequences for both hetertrophic and autotrophic microbial communities.

### Funding sources:
This research was sponsored by the US National Science Foundation Division of Ocean Sciences program grant #2516814



## Repository Overview:
In this repository you will find the code used to analyze this data and all raw data <br /> <br />
We have tried to clearly index each script and file below but if you have any questions please email me: zquinlan@gmail.com <br /> <br />
If you're interested in using this data for otehr analyses, please reach out! There are so many questions that could be answered with the data and not enough time to answer them all...<br /><br />
All raw data is in the subdirectory data/raw/

*****
# Contents:
## code - all the code that we used to analyzed the data in the above manuscript
### Aqualog - code to analyze raw fDOM scans [written by Sean Swift](https://github.com/soswift/aqualog) and based on [matlab code](https://github.com/Zquinlan/fDOMmatlab) from Craig E. Nelson and Zachary A. Quinlan 
### ProcessFDOM.R - Code that utilizes the fDOM scripts from S. Swift to make a single summaryDataMatrix for analysis
### tempLight.R - Processing the light and temperature data from the light remineralization

<br /><br />
## data - raw data, plots, and analyzed spreadsheets we exported during analysis
* We have split this into data from two experiments - a light remineralization and a dark remineralization
** not all of this was used in the publication <br />
### analysis:
- In here there are many exports from statistical analyses and some curated datasets although the majority that are used, remain in the scripts themselves.<br />

### plots:
- Plots and figures generated in R<br />

### raw -- Some additional dataframes are not identified in the list below. They were not helpful to us but we are leaving them in here in case others could utilize them


## Updating the submodule
- If this is a fresh clone run
```
git submodule --init
```
- If you want to update the submodule
```
git submodule update
```
