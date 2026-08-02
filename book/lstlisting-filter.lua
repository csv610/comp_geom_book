function CodeBlock(el)
  if el.classes[1] then
    local lang = el.classes[1]
    local caption = el.attributes.caption or ""
    local label = el.attributes.label or ""
    
    local result = "\\begin{lstlisting}[language=" .. lang
    if caption ~= "" then
      result = result .. ", caption={" .. caption .. "}"
    end
    if label ~= "" then
      result = result .. ", label={" .. label .. "}"
    end
    result = result .. "]\n"
    result = result .. el.text
    result = result .. "\n\\end{lstlisting}"
    return pandoc.RawBlock("latex", result)
  end
  return el
end

function InlineCode(el)
  return pandoc.RawInline("latex", "\\texttt{" .. el.text .. "}")
end