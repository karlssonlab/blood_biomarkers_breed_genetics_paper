# util.make_breed_image.R
# Breed-image helpers: scale breed photos by breed height and build labelled rows of breed images.
# Sourcing this file runs pad_all_pngs_by_breed_height(), which rewrites breeds_resized/ in the image folder
# when breeds/ holds photos. Without the photos (they are not shared), nothing is written: the rows
# are built from breeds_resized/ in the image folder if it holds images, and otherwise show the breed names
# only, with an empty space where each photo would be (breeds in breed_photo_list, util.cleaning.R).
#
# Provides: pad_all_pngs_by_breed_height(), make_breed_figure_custom_lists()
#           (used by plot_fig_4_panel_BREED_SCORE.R and plot_fig_6_GLOB_POT.R).
# Produces: the breed-photo rows of Fig. 4G and Fig. 6A-B (drawn by the scripts that source this).
# Reads:    ../images_used_to_make_figures_do_not_share/breed_images/breeds/*.png; breeds_resized/*.png in the image folder;
#           raw_S12_BREED_PHENOS (data S12, must be loaded first);
#           standardize_breed_names() and breed_case() from util.cleaning.R.
# Writes:   breeds_resized/*.png in the image folder (breed_resized_dir, util.cleaning.R; only when breeds/ holds
#           photos); panel images for make_breed_figure_custom_lists() go to a temporary
#           folder.
# Run after: nothing; source after util.cleaning.R and after data S12 (raw_S12_BREED_PHENOS) is
#           loaded.

library(cowplot)
library(magick)
library(tidyverse)

# ---- Settings ----
# Breed images are not shared because they are copyrighted (breed_photo_dir, util.cleaning.R).
main_dir <- breed_photo_dir   # the original photos are in main_dir/breeds/
breed_min_px <- 150   # pixel height of the shortest breed's photo in breed_resized_dir
breed_max_px <- 500   # pixel height of the tallest breed's photo in breed_resized_dir

# ---- Resize breed images by breed height ----

#' Resize breed PNGs so that image height scales with breed height
#'
#' Reads PNGs from breeds/, rescales breed height (cm) to a pixel height between min_px and max_px,
#' resizes each image to that height keeping its aspect ratio, and writes it to breed_resized_dir
#' (breeds_resized/ in the image folder).
#' Breeds without a height in data S12 are skipped.
pad_all_pngs_by_breed_height <- function() {
  src_dir  <- paste0(main_dir, "/breeds")
  out_dir  <- breed_resized_dir
  min_px   <- breed_min_px   # height of the shortest breed
  max_px   <- breed_max_px   # height of the tallest breed

  # Breed names come from the file names
  png_files <- list.files(src_dir, pattern = "\\.png$", full.names = TRUE)
  breeds_df <- tibble(
    filename = png_files,
    breed    = basename(png_files) |>
      str_remove("\\.istock\\.png$") |>
      str_replace_all("_", " ")
  )
  breeds_df <- standardize_breed_names(breeds_df, breed)

  # Keep breeds with a height in data S12
  breeds_df <- breeds_df |>
    left_join(raw_S12_BREED_PHENOS |>
                select(breed, breed.height.cm) |>
                standardize_breed_names(breed) |>   # data S12 names use underscores, like the file names
                distinct(breed, .keep_all = TRUE),
              by = "breed")
  no_height <- breeds_df$breed[is.na(breeds_df$breed.height.cm)]
  if (length(no_height)) {
    warning("Breed photos without a height in data S12 (not resized): ", paste(no_height, collapse = ", "))
  }
  breeds_df <- drop_na(breeds_df, breed.height.cm)
  if (nrow(breeds_df) == 0) {
    stop("No breed photo file names matched a breed in data S12 after standardization; check the file names.")
  }

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  # Breed heights -> target pixel heights
  breeds_df <- breeds_df |>
    mutate(scaled_height = scales::rescale(breed.height.cm, to = c(min_px, max_px)))

  resize_and_save <- function(file, breed, new_height) {
    img  <- image_read(file)
    info <- image_info(img)
    new_width <- info$width * (new_height / info$height)

    # "!" forces the exact dimensions
    img_resized <- image_resize(
      img, paste0(round(new_width), "x", round(new_height), "!")
    )

    out_path <- file.path(out_dir, paste0(str_replace_all(breed, " ", "_"), ".istock.png"))
    image_write(img_resized, path = out_path)
    out_path
  }

  pwalk(
    list(breeds_df$filename, breeds_df$breed, breeds_df$scaled_height),
    resize_and_save
  )

  message("Resized images saved to: ", out_dir)
}

# ---- Run on source ----
if (length(list.files(file.path(main_dir, "breeds"), pattern = "\\.png$"))) {
  pad_all_pngs_by_breed_height()
} else {
  message("No breed photos in ", main_dir, "/breeds: breed rows show names only.")
}

# ---- Breed-name rows (without the photos) ----

# Breed names as labels: one word per line ("pit bull" kept together), padded so every label
# has the same number of lines
breed_label_text <- function(breed) {
  lab <- str_replace_all(breed_case(breed), "(?<!pit) (?!bull)", "\n")
  n   <- str_count(lab, "\n") + 1
  paste0(lab, str_dup("\n", max(n) - n))
}

# Rows of breed names with an empty space above each, in place of the photos
breed_name_rows <- function(low_breeds, high_breeds, font_size) {
  breeds <- standardize_breed_names(
    tibble(breed = c(low_breeds, high_breeds),
           plotset = rep(1:2, c(length(low_breeds), length(high_breeds)))), breed) %>%
    filter(breed %in% breed_photo_names()) %>%
    mutate(breed_label = breed_label_text(breed))   # same number of lines in both rows
  one_row <- function(labels) {
    if (!length(labels)) return(ggdraw())
    plot_grid(plotlist = lapply(labels, function(lab)
      plot_grid(ggdraw(), ggdraw() + draw_label(lab, size = font_size, y = 1, vjust = 1, hjust = 0.5,
                                                lineheight = 0.8),
                ncol = 1, rel_heights = c(1, 0.15))), nrow = 1)
  }
  list(low  = one_row(breeds$breed_label[breeds$plotset == 1]),
       high = one_row(breeds$breed_label[breeds$plotset == 2]))
}

# ---- Labelled breed-image rows ----

#' Build labelled breed-image panels for one phenotype
#'
#' Produces two one-row panels of breed images with labels, low_breeds and high_breeds (each left
#' to right). Images keep their relative sizes (the tallest image in img_dir maps to max_px), are
#' padded to a common canvas (bottom-aligned) and combined with cowplot.
#' Without photos in img_dir, returns rows of breed names instead (breed_name_rows()).
#' @param phenotype_to_plot Name for the console message and the temporary folder.
#' @param low_breeds,high_breeds Breed names for the two rows; breeds without a photo are dropped.
#' @param max_px Height (px) of the tallest image in img_dir.
#' @param font_size Label size (pt).
#' @param img_dir Folder of resized breed PNGs.
#' @return A list with elements `low` and `high` (cowplot grids).
make_breed_figure_custom_lists <- function(
    phenotype_to_plot,
    low_breeds,
    high_breeds,
    max_px = 500,
    font_size = 6,   # pt (Science minimum for labels)
    img_dir = breed_resized_dir   # output of pad_all_pngs_by_breed_height()
) {
  message("Starting figure generation for phenotype: ", phenotype_to_plot)
  if (!length(list.files(img_dir, pattern = "\\.png$")))
    return(breed_name_rows(low_breeds, high_breeds, font_size))

  # Temporary folder for the scaled images of this phenotype
  outdir <- file.path(tempdir(), "breeds_scaled", phenotype_to_plot)
  if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

  # Requested breeds, their panel (1 = low, 2 = high) and expected PNG paths
  breeds <- tibble(input_breed = c(low_breeds), plotset = 1) %>%
    bind_rows(tibble(input_breed = c(high_breeds), plotset = 2)) %>%
    mutate(breed = input_breed)
  breeds <- standardize_breed_names(breeds, breed)
  breeds <- breeds %>%
    mutate(
      filename = file.path(img_dir, paste0(str_replace_all(breed, " ", "_"), ".istock.png"))
    )

  # Keep breeds with an image
  png_paths <- tibble(filename = list.files(img_dir, pattern = "\\.png$", full.names = TRUE))
  breeds <- breeds %>%
    inner_join(png_paths, by = "filename")
  if (nrow(breeds) == 0) {   # no photo for any requested breed: show names only
    message("No photos in '", img_dir, "' for the requested breeds; showing names only.")
    return(breed_name_rows(low_breeds, high_breeds, font_size))
  }

  # Original dimensions of every PNG in the folder
  all_breeds_info <- tibble(
    breed    = list.files(img_dir, pattern = "\\.png$") %>%
      str_replace("\\.istock\\.png$", "") %>%
      str_replace_all("_", " "),
    filename = list.files(img_dir, pattern = "\\.png$", full.names = TRUE)
  ) %>%
    mutate(
      info        = map(filename, ~ image_info(image_read(.x))),
      orig_height = map_dbl(info, "height"),
      orig_width  = map_dbl(info, "width")
    ) %>%
    select(-info)

  # The tallest image in the folder sets the scale (max_px), so sizes are comparable across panels
  max_height_all <- max(all_breeds_info$orig_height)
  breeds <- breeds %>%
    left_join(all_breeds_info, by = c("filename", "breed")) %>%
    mutate(
      height_scaled = orig_height * (max_px / max_height_all),
      width_scaled  = orig_width  * (height_scaled / orig_height)
    )

  # Common canvas size
  white_width  <- max(breeds$width_scaled)
  white_height <- max_px

  # Resize, then pad to the common canvas, bottom-aligned
  breeds <- breeds %>%
    mutate(outfile = str_replace(filename, fixed(img_dir), outdir))
  breeds <- breeds %>%
    mutate(
      write_result = pmap(
        list(filename, width_scaled, height_scaled, outfile),
        ~ {
          img     <- image_read(..1)
          resized <- image_resize(img, geometry = paste0(round(..2), "x", round(..3), "!"))
          padded  <- image_extent(
            resized,
            geometry = paste0(round(white_width), "x", round(white_height)),
            gravity  = "south",
            color    = "white"
          )
          image_write(padded, path = ..4, format = "png")
          NULL
        }
      )
    ) %>%
    select(-write_result)

  # Labels: one word per line, the same number of lines for every breed
  breeds <- breeds %>%
    mutate(rel_width = 1, breed_label = breed_label_text(breed))

  # One-row grid of image-over-label panels
  make_plot_from_breeds <- function(breeds_subset) {
    if (!nrow(breeds_subset)) return(ggdraw())   # no photo for any breed in this row: leave it blank
    image_label_grobs <- pmap(
      list(breeds_subset$outfile, breeds_subset$breed_label),
      function(png_path, label) {
        img <- image_read(png_path)

        image_grob <- ggdraw() +
          draw_image(img, x = 0.5, hjust = 0.5, y = 0, vjust = 0)

        label_grob <- ggdraw() +
          draw_label(label, size = font_size, y = 1, vjust = 1, hjust = 0.5, lineheight = 0.8)

        plot_grid(image_grob, label_grob, ncol = 1, rel_heights = c(1, 0.15))
      }
    )

    if (length(image_label_grobs) == 1) return(image_label_grobs[[1]])   # nothing to align
    plot_grid(
      plotlist   = image_label_grobs,
      nrow       = 1,
      align      = "v",
      axis       = "tb",
      rel_widths = breeds_subset$rel_width
    )
  }

  list(
    low  = make_plot_from_breeds(filter(breeds, plotset == 1)),
    high = make_plot_from_breeds(filter(breeds, plotset == 2))
  )
}
