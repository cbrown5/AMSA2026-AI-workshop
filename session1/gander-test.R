# 
#        "key": "Ctrl+Cmd+G",

#Try this model: 
chat <- ellmer::chat_openrouter(
    model = "qwen/qwen3.8-flash",
    api_args = list(
      generationConfig = list(
        thinkingConfig = list(thinkingLevel = "minimal")
      )
    )
  )
