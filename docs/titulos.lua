-- Traduz os titulos padrao das paginas de funcao (o altdoc os gera em ingles).
local titulos = {
  ["Description"] = "Descrição",
  ["Usage"]       = "Uso",
  ["Arguments"]   = "Argumentos",
  ["Details"]     = "Detalhes",
  ["Value"]       = "Valor",
  ["Examples"]    = "Exemplos",
  ["References"]  = "Referências",
  ["See Also"]    = "Veja também",
  ["Note"]        = "Nota",
  ["Author(s)"]   = "Autores"
}

function Header(h)
  local novo = titulos[pandoc.utils.stringify(h.content)]
  if novo and h.level == 3 then
    h.content = pandoc.Inlines(novo)
    return h
  end
end
