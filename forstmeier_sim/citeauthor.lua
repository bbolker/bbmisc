-- [@key]{.citeauthor} -> author names only (author-date styles)
function Pandoc(doc)
  local function authors(span)
    if not span.classes:includes("citeauthor") then return nil end
    local cite
    span:walk({Cite = function(c) cite = c end})
    if not cite then return nil end
    cite.citations[1].mode = "AuthorInText"
    local out = pandoc.utils.citeproc(pandoc.Pandoc({pandoc.Para({cite})}, doc.meta))
    local res
    out.blocks[1]:walk({Cite = function(c) res = c end})
    local keep = pandoc.Inlines({})
    for _, el in ipairs(res.content) do
      if el.t == "Str" and el.text:match("^%(") then break end
      keep:insert(el)
    end
    if #keep > 0 and keep[#keep].t == "Space" then keep:remove() end
    -- an empty suppressed-author cite keeps the work in the reference list
    local nocite = doc.meta.nocite or pandoc.MetaInlines({})
    nocite:insert(pandoc.Cite({}, {pandoc.Citation(cite.citations[1].id, "NormalCitation")}))
    doc.meta.nocite = nocite
    return keep
  end
  doc.blocks = doc.blocks:walk({Span = authors})
  return doc
end
