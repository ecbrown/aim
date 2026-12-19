-- Copyright (C) 2026 Eric C. Brown
function Image(image)
  if image.src:match("^figures/.*%.pdf$") then
    image.src = image.src:gsub("%.pdf$", ".svg")
  end
  return image
end
