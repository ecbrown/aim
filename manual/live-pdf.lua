-- Copyright (C) 2026 Eric C. Brown
-- Activate the native 3D annotation only in the separately built PDF edition.
function Figure(figure)
  if figure.identifier ~= 'fig-water-density-topology' then
    return nil
  end
  local result = figure:walk({
    Image = function(img)
      if img.src ~= 'figures/h2o-test-graph.pdf' then
        return nil
      end
      return pandoc.RawInline('latex',
        '\\AimWaterLiveModel{figures/h2o-test-graph.pdf}{figures/h2o-live-graph.u3d}')
    end
  })
  local instructions = pandoc.read(
    'Click the figure to activate the 3D model in a compatible PDF viewer. Use its toolbar and model navigation pane.',
    'markdown')
  result.caption.long:insert(instructions.blocks[1])
  return result
end
