#include "core/customizer/ParameterOverrides.h"

#include <glib.h>

#include <algorithm>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <variant>

#include "core/Expression.h"
#include "core/customizer/ParameterObject.h"

namespace {

/*! Encode a typed JSON value the way parameter sets store it. */
boost::property_tree::ptree encodeValue(const ParameterObject& parameter, const nlohmann::json& value)
{
  // Custom parameters are stored as JSON text, all others as their plain text.
  const bool plainText = value.is_string() && parameter.type() != ParameterObject::ParameterType::Custom;
  boost::property_tree::ptree encoded;
  encoded.data() = plainText ? value.get<std::string>() : value.dump();
  return encoded;
}

/*! Only accept a JSON type that fits: text parameters would swallow anything. */
bool isCompatible(const ParameterObject& parameter, const nlohmann::json& value)
{
  switch (parameter.type()) {
  case ParameterObject::ParameterType::Bool:   return value.is_boolean();
  case ParameterObject::ParameterType::String: return value.is_string();
  case ParameterObject::ParameterType::Number: return value.is_number();
  case ParameterObject::ParameterType::Vector: return value.is_array();
  case ParameterObject::ParameterType::Enum:   return value.is_number() || value.is_string();
  case ParameterObject::ParameterType::Custom: return true;
  }
  return false;
}

nlohmann::json literalToJson(const Expression *expression)
{
  if (const auto *literal = dynamic_cast<const Literal *>(expression)) {
    if (literal->isBool()) return literal->toBool();
    if (literal->isDouble()) return literal->toDouble();
    if (literal->isString()) return literal->toString();
  } else if (const auto *vector = dynamic_cast<const Vector *>(expression)) {
    auto items = nlohmann::json::array();
    for (const auto& child : vector->getChildren()) {
      items.push_back(literalToJson(child.get()));
    }
    return items;
  }
  return nullptr;
}

}  // namespace

void ParameterOverrides::setValues(const ParameterSet& set)
{
  values.clear();
  for (const auto& [name, value] : set) {
    values.emplace(name, value);
  }
}

bool ParameterOverrides::setValues(const std::string& jsonObject)
{
  const auto parsed = nlohmann::json::parse(jsonObject, nullptr, false);
  if (!parsed.is_object()) return false;

  values.clear();
  for (const auto& [name, value] : parsed.items()) {
    values.emplace(name, value);
  }
  return true;
}

std::shared_ptr<Expression> ParameterOverrides::valueFor(const Assignment& declaration) const
{
  const auto found = values.find(declaration.getName());
  if (found == values.end()) return nullptr;

  const auto parameter = ParameterObject::fromAssignment(&declaration, "");
  if (!parameter) return nullptr;

  boost::property_tree::ptree encoded;
  if (const auto *value = std::get_if<nlohmann::json>(&found->second)) {
    if (!isCompatible(*parameter, *value)) return nullptr;
    encoded = encodeValue(*parameter, *value);
  } else {
    encoded = std::get<boost::property_tree::ptree>(found->second);
  }
  if (!parameter->importValue(encoded, true)) return nullptr;
  if (auto *text = dynamic_cast<StringParameter *>(parameter.get())) {
    // The length limit counts bytes and may have cut a UTF-8 character in half.
    while (!text->value.empty() && !g_utf8_validate(text->value.c_str(), -1, nullptr)) {
      text->value.pop_back();
    }
  }

  Assignment effective(declaration.getName(), declaration.getExpr());
  parameter->apply(&effective);
  return effective.getExpr();
}

AssignmentList uniqueDeclarations(const AssignmentList& declarations)
{
  AssignmentList unique;
  std::set<std::string> seen;
  for (auto it = declarations.rbegin(); it != declarations.rend(); ++it) {
    if (seen.insert((*it)->getName()).second) unique.push_back(*it);
  }
  std::reverse(unique.begin(), unique.end());
  return unique;
}

nlohmann::json describeParameters(const AssignmentList& declarations,
                                  const ParameterOverrides& overrides)
{
  auto output = nlohmann::json::array();
  for (const auto& declaration : uniqueDeclarations(declarations)) {
    const auto parameter = ParameterObject::fromAssignment(declaration.get(), "");
    if (!parameter) continue;
    auto description = parameter->describe();
    const auto value = overrides.valueFor(*declaration);
    description["value"] = literalToJson(value ? value.get() : declaration->getExpr().get());
    output.push_back(std::move(description));
  }
  return output;
}
