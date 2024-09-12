library(httr2) # For requests to API
library(dplyr) # For data manipulation

# Get API key for Gigamaps
api_key <- Sys.getenv("GIGAMAPS_SCHOOL_KEY")

# Create get request for Nigeria, 1000 school locations
req <- request("https://uni-ooi-giga-maps-service.azurewebsites.net/api/v1/schools_location") %>% 
  req_headers('accept' = 'application/json',
              'Authorization' = paste('Bearer', api_key)) %>% 
  req_url_path_append("country/NGA") %>%
  req_url_query(size = 1000)

#Iteratively request all schools, looping over page, save in folder
req_perform_iterative(req,
                      iterate_with_offset("page"),
                      max_reqs = Inf,
                      path = "output/data/gigamaps_schools/api_response_nga_locations/nga_school_locations_page{i}.json",
                      on_error = "return")

# Read in downloaded responses and combine into df
resps <- lapply(list.files("output/data/gigamaps_schools/api_response_nga_locations", full.names = T),
                  function(x) {
                    raw_resp <- jsonlite::read_json(x)
                    bind_rows(raw_resp$data)
                    }
                ) %>% 
  bind_rows()

# Save data as a CSV
write.csv(resps, 
          "output/data/gigamaps_schools/all_nga_school_locations.csv",
          row.names = F)

