#Genevieve Dallmeyer-Drennen
# simple shiny to plot field work coordinates, may 2026 Vieques Puerto Rico 
# June 5th, 2026



# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.

library(shiny)
library(leaflet)
library(mapview)
library(sf)


# load data with coordinates of sampling locations
metadata_2026 <- read.csv("~/Documents/ReichLab/summer26/pyro_summer26/Vieques_field_data_2026.csv")
# convert to sf 
vqs_sf <- st_as_sf(metadata_2026, coords = c("Longitude_W", "Latitude_N"),  crs = 4326)


# Define UI
ui <- fluidPage(
  titlePanel("Pyro Sampling Locations, May 2026"),
    mainPanel(
      leafletOutput("my_map", height = "600px") # render map 
    )
  )


# Define Server
server <- function(input, output, session) {
  
  # Create a reactive expression for the map
  output$my_map <- renderLeaflet({
    
    m <- mapview(vqs_sf, zcol = "Day_or_Night", color = c("yellow", "purple"))
    
    m@map # Extract the leaflet object for rendering
  })
}

# Run the App
shinyApp(ui = ui, server = server)
